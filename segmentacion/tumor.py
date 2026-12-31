"""Segmentación semiautomática de un tumor nasosinusal en TC, a partir de puntos marcados por la persona, y medida de lo que le hace al hueso y a los vecinos.
La usan tumor-trabajador.js (visor, con Pyodide) y pruebas/tumor_prueba.py. Solo numpy, scipy y scikit-image. Estimación automática sin validar en pacientes.
Grilla: x hacia la derecha del paciente, y adelante, z arriba, isotrópica (la misma de nucleo.remuestrear)."""
import gzip, json, struct
import numpy as np, scipy.ndimage as nd
from scipy.optimize import minimize
from skimage.measure import marching_cubes
from skimage.morphology import convex_hull_image
from skimage.segmentation import watershed

class Aviso(Exception): pass
D3 = np.diag([-1., -1., 1.])

def dist(M, esp, tope=99.):                                                    # distancia en mm hasta M
    return nd.distance_transform_edt(~M).astype(np.float32) * esp if M.any() else np.full(M.shape, tope, np.float32)

def cresta(v, s):                                                              # lámina brillante fina (pared ósea); igual que en nucleo.py
    xx, yy, zz, xy, xz, yz = (nd.gaussian_filter(v, s, order=o) for o in ((2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1)))
    q = (xx + yy + zz) / 3; a, b, c = xx - q, yy - q, zz - q; p = np.sqrt(np.maximum((a * a + b * b + c * c + 2 * (xy * xy + xz * xz + yz * yz)) / 6, 1e-9))
    r = np.clip((a * (b * c - yz * yz) - xy * (xy * c - yz * xz) + xz * (xy * yz - b * xz)) / (2 * p ** 3), -1, 1)
    return np.maximum(0, -(q + 2 * p * np.cos(np.arccos(r) / 3 + 2 * np.pi / 3))) * s * s

# ---------- Espejo: el lado sano dice qué paredes deberían estar ----------
def plano_medio(q, Ainv, a_lps, esp, dims, sem):
    """Busca el plano de simetría de la cara con el volumen a baja resolución. Devuelve punto y normal en índices de la caja."""
    g = 3.2; k = g / esp; n = (np.array([150, 130, 120]) / g).astype(int); c = np.array(dims) / 2; c[1:] = sem[1:]
    ini = c - n / 2 * k; M = Ainv @ a_lps; R = M[:3, :3] * k; o = M[:3, :3] @ ini + M[:3, 3]
    v = nd.affine_transform(q, R, o, output_shape=tuple(n), output=np.float32, order=1, cval=0); hay = nd.affine_transform(np.ones(q.shape, np.uint8), R, o, output_shape=tuple(n), order=0) > 0
    v = nd.gaussian_filter(np.minimum(v, v[hay].max() * .75 if hay.any() else 1), .7); v -= v[hay].mean(); v[~hay] = 0; h = hay.astype(np.float32)
    def malo(p):
        a, b = np.radians(p[1:]); w = np.array([np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)]); S = np.eye(3) - 2 * np.outer(w, w); x = (n - 1) / 2 + w * p[0]
        z = nd.affine_transform(v, S, 2 * (x @ w) * w, order=1, cval=0); u = nd.affine_transform(h, S, 2 * (x @ w) * w, order=0, cval=0) * h
        return -float((v * z).sum() / max(1e-6, np.sqrt((v * v * u).sum() * (z * z * u).sum())))
    e = min((malo((x, 0, 0)), x) for x in range(-10, 11, 2))[1]
    r = minimize(malo, (e, 0, 0), method='Powell', options=dict(xtol=.05, ftol=1e-4, maxfev=160), bounds=((-14, 14), (-15, 15), (-15, 15)))
    a, b = np.radians(r.x[1:]); w = np.array([np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)]); return ini + ((n - 1) / 2 + w * r.x[0]) * k, w, -float(r.fun)

class Espejo:
    def __init__(s, c, w): s.w = w; s.S = np.eye(3) - 2 * np.outer(w, w); s.o = 2 * (np.asarray(c) @ w) * w
    def __call__(s, M, order=1, cval=0., C=None):                              # C: calcula solo ese recorte
        o, n = (s.o, M.shape) if C is None else (s.o + s.S @ [c.start for c in C], tuple(c.stop - c.start for c in C))
        if M.dtype == bool: return nd.affine_transform(M.astype(np.uint8), s.S, o, output_shape=n, order=0) > 0
        return nd.affine_transform(M, s.S, o, output_shape=n, order=order, cval=cval)
    def lado(s, p, esp): return (np.asarray(p) - s.o / 2) @ s.w * esp             # mm hacia la derecha del paciente desde el plano medio

# ---------- Segmentación ----------
def bola(forma, P, r, esp):
    M = np.zeros(forma, bool)
    for p in P:
        p = np.asarray(p, float); a = np.maximum(np.floor(p - r / esp), 0).astype(int); b = np.minimum(np.ceil(p + r / esp) + 1, forma).astype(int); g = np.indices(tuple(b - a)) + a[:, None, None, None]
        M[tuple(slice(*t) for t in zip(a, b))] |= ((g - p[:, None, None, None]) ** 2).sum(0) * esp ** 2 <= r * r
    return M

def tejidos(v, esp):
    """Suaviza según el ruido y separa aire, hueso (incluidas las láminas finas) y el resto."""
    g = nd.gaussian_filter(v, .45 / esp); c = nd.distance_transform_edt((g > -20) & (g < 125)) * esp > 3.5; s = float(np.median(abs(v[c] - nd.gaussian_filter(v, 1.2 / esp)[c])) * 1.48) if c.sum() * esp ** 3 > 800 else 15.
    w = nd.gaussian_filter(v, min(1.1, .4 + s / 70)); V = np.maximum(w, -150); R = nd.gaussian_filter(V, .5) + 2 * cresta(V, .48 / esp)
    umbral = max(90., float(np.percentile(R[c], 99.5))) if c.sum() * esp ** 3 > 800 else 110.; pared = (R > umbral) & (w > -200); return w, pared, min(umbral, 190.), s, R

def interior(v, esp):                                                          # cabeza rellena, corte por corte: separa el aire de adentro del de afuera
    p = int(8 / esp); f = 2; s = nd.binary_closing(np.pad(v[::f, ::f, ::f] > -300, ((p, p), (p, p), (0, 0))), np.ones((3, 3, 1)), iterations=max(1, int(4.5 / esp / f)))[p:-p, p:-p]
    s = np.stack([nd.binary_fill_holes(s[:, :, k]) for k in range(s.shape[2])], 2); s = nd.binary_erosion(s, np.ones((3, 3, 1)), iterations=max(1, int(3 / esp / f)), border_value=1)
    return np.repeat(np.repeat(np.repeat(s, f, 0), f, 1), f, 2)[tuple(slice(n) for n in v.shape)]

def crecer(M, T, veces): return nd.binary_dilation(T, iterations=max(1, int(round(veces))), mask=M)

def segmentar(v, esp, sem, neg, tol, fuga, L, espejo):
    """sem, neg: puntos (índices) dentro y fuera del tumor. tol: amplitud de densidad (1 = normal). fuga: mm; por pasos más angostos que el doble no se escapa.
    L: estructuras ya segmentadas {clave: máscara}. Devuelve máscaras y datos."""
    w, pared, umbral, s, R = tejidos(v, esp); X = dict(R=R); sem = [np.asarray(p, float) for p in sem]; forma = np.array(v.shape); cerca = bola(v.shape, sem, 2.2, esp); f = w[cerca]
    if not len(f): raise Aviso('El punto quedó fuera del estudio.')
    m = float(np.median(f)); dens = f[(f > -60) & (f < 230)]; hueso = v > 200
    if m < -250: raise Aviso('Ese punto está en el aire. Tocá en el centro de la lesión, sobre la cara de corte.')
    if m < -45: raise Aviso('Ese punto está en grasa. Tocá en el centro de la lesión, sobre la cara de corte.')
    osea = m > 230 or len(dens) < .3 * len(f); vetado = bola(v.shape, [np.asarray(p, float) for p in neg], 3, esp) if len(neg) else np.zeros(v.shape, bool); cab = interior(v, esp)
    aire = (w < -400) & cab; datos = dict(osea=bool(osea), ruido=round(s, 1), umbral=umbral)
    vetar = np.zeros(v.shape, bool)
    for k, M in L.items():
        if k.startswith(('ojo', 'optico', 'carotida')) and '_est' not in k: vetar |= M
    if osea:
        corte = max(160., .4 * m); H = (w > corte) & ~vetado & cab; Hm = espejo(H); D = nd.distance_transform_edt(H) * esp; r0 = max(D[cerca].max(), .8)
        exceso = H & (dist(Hm, esp) > 1.1); q = nd.binary_opening(exceso, iterations=max(1, int(1 / esp)))   # lo que no está del otro lado
        lab, _ = nd.label(q); i = [x for x in np.unique(lab[bola(v.shape, sem, 3.5, esp)]) if x]; T = np.isin(lab, i) if i else None
        if T is None or T.sum() * esp ** 3 < 20: lab, _ = nd.label(D > .55 * r0); i = [x for x in np.unique(lab[cerca]) if x]; T = np.isin(lab, i); T = crecer(H, T, .55 * r0 / esp + 1)
        else: T = crecer(exceso, T, 1.2 / esp)
        T = nd.binary_fill_holes(nd.binary_closing(T, iterations=2)); datos.update(centro=m); return dict(tumor=T, sec=np.zeros_like(T)), datos, dict(w=w, pared=pared, aire=aire, cab=cab, ext=np.zeros_like(T), ruido=s, R=R, ter=aire)
    m = float(np.median(dens)); a = tol * max(30, 2.2 * s); lo, hi = m - a, m + 1.25 * a; datos.update(centro=round(m, 1), rango=[round(lo), round(hi)])
    blando = (w > lo) & (w < hi) & ~pared & ~hueso & ~vetado & ~vetar & cab
    D = nd.distance_transform_edt(blando).astype(np.float32) * esp; sem2 = []
    for p in sem:                                                              # se corre al lugar más grueso cercano
        b = bola(v.shape, [p], 3, esp); i = np.argmax(np.where(b, D, 0)); sem2.append(np.unravel_index(i, D.shape))
    grueso = min(D[p] for p in sem2)
    if grueso <= 0: raise Aviso('No encontré tejido de densidad pareja en ese punto. Tocá más al centro de la lesión.')
    r = min(fuga, max(.5, .6 * grueso)); lab, _ = nd.label(D > r); ids = {lab[p] for p in sem2} - {0}; nuc = np.isin(lab, list(ids))
    # territorio nasosinusal: aire de adentro, su espejo y los senos ya segmentados con su espejo
    ter = aire.copy()
    for k, M in L.items():
        if k.startswith(('maxilar', 'etmoides', 'esfenoides', 'frontal', 'celda', 'drenaje')): ter |= M
    ter &= abs(espejo.lado(np.indices((v.shape[0], 1, 1)).reshape(3, -1).T + np.array([0, sem[0][1], sem[0][2]]), esp))[:, None, None] < 46; ter |= espejo(ter) & cab
    dt = dist(ter, esp)
    if dt[sem2[0]] > 14: raise Aviso('Ese punto está lejos de la fosa nasal y los senos. Tocá sobre la lesión.')
    we = espejo(w, cval=-1000.); par = blando & (we > lo) & (we < hi) & ~espejo(pared) & (dt > 2.5)
    lab, n = nd.label(nd.distance_transform_edt(par) * esp > 1.1); t = np.bincount(lab.ravel()); t[0] = 0; ext = np.isin(lab, np.flatnonzero(t * esp ** 3 > 40))   # tejido normal de afuera de los senos: está igual del otro lado
    ext &= (D < nd.maximum_filter(espejo(D), int(3 / esp) | 1) + 1.5) & ~bola(v.shape, sem, 5, esp); zona = crecer(blando, nuc, r / esp + 1)
    if (zona & ext).any() or len(neg):                                         # comunicado con un vecino de igual densidad: se corta en el cuello o donde debería estar la pared
        lb, _ = nd.label(D > max(r, .55 * grueso)); mk = np.zeros(v.shape, np.int32); mk[np.isin(lb, list({lb[p] for p in sem2} - {0})) & (dt < 1.5) & ~ext] = 1
        for p in sem2: mk[p] = 1
        mk[ext] = 2
        if len(neg): mk[nd.binary_dilation(vetado, iterations=2) & zona] = 2
        muro = nd.gaussian_filter(np.maximum(np.clip((X['R'] - m) / (umbral - m), 0, 1), .45 * espejo(X['R'] > umbral)).astype(np.float32), .7)
        W = watershed(4 * muro - np.minimum(nd.gaussian_filter(D, 1.), 4), mk, mask=zona | ext); T = zona & (W == 1); lb, _ = nd.label(T); T = np.isin(lb, list({lb[p] for p in sem2} - {0}))
        q = nd.binary_dilation(T) & (W == 2) & ~pared; datos['corte_libre_cm2'] = round(float(q.sum() * esp ** 2 / 100), 1)
    else: T = zona
    T = nd.binary_closing(T, iterations=max(1, int(round(1 / esp)))) & (w > -200) & ~vetado & ~vetar & (~pared | T) | T
    T = nd.binary_dilation(T, iterations=1) & (w > -250) & (w < hi + 60) & ~pared & ~vetar & ~vetado & ~ext | T   # borde de volumen parcial
    F = nd.binary_fill_holes(T); T = F & ((w > -200) | T)                      # calcificaciones, restos de pared y necrosis quedan adentro
    if T.sum() * esp ** 3 < 60: raise Aviso('La lesión que encontré en ese punto es demasiado chica para medirla. Probá con otro punto o con más tolerancia.')
    # dentro de lo marcado, ¿hay una zona menos densa que el punto elegido? Puede ser secreción retenida, edema o necrosis
    I = nd.binary_erosion(T, iterations=max(1, int(.8 / esp))) & (w < 180); g = nd.gaussian_filter(np.where(I, v, 0).astype(np.float32), 1.6 / esp) / np.maximum(nd.gaussian_filter(I.astype(np.float32), 1.6 / esp), .05); sec = np.zeros_like(T); z = g[I]
    if len(z) * esp ** 3 > 500:
        ref = float(np.median(g[bola(v.shape, sem2, 3, esp) & I])) if (bola(v.shape, sem2, 3, esp) & I).any() else m; cand = np.linspace(ref - 45, ref - 6, 27); mejor = (0, None)
        for c in cand:
            A, B = z[z < c], z[z >= c]
            if len(A) < .04 * len(z) or len(B) < .1 * len(z): continue
            e = len(A) * len(B) / len(z) ** 2 * (B.mean() - A.mean()) ** 2 / max(z.var(), 1); mejor = max(mejor, (e, c)) if mejor[1] is not None else (e, c)
        if mejor[1] is not None and mejor[0] > .6:
            A = I & (g < mejor[1]); da = float(v[A].mean()); db = float(v[I & ~A].mean())
            if db - da > max(11, .4 * s):
                lb, n = nd.label(nd.binary_opening(A, iterations=2)); t = np.bincount(lb.ravel()); t[0] = 0; sec = nd.binary_dilation(np.isin(lb, np.flatnonzero(t * esp ** 3 > 250)), iterations=4, mask=T & (g < mejor[1] + 3)); datos['sec_uh'] = round(da)
    return dict(tumor=T, sec=sec), datos, dict(w=w, pared=pared, aire=aire, cab=cab, ext=ext, ruido=s, R=R, ter=ter)

# ---------- Hueso, vecinos y contenido ----------
REG = ['orbita', 'craneo', 'mejilla', 'posterior', 'paladar', 'interna']
def area(M, gros, esp): return float((esp ** 3 / np.maximum(gros[M], esp)).sum() / 100)   # cm² de lámina, según su espesor
def centro(M): p = np.argwhere(M); return p[np.argmin(((p - p.mean(0)) ** 2).sum(1))].astype(float)

def analizar(v, esp, E, X, L, espejo, datos, grueso, calibrada=True):
    """Todo se compara con el otro lado de la cara, en espejo. Trabaja en un recorte alrededor de la lesión."""
    mm = 1 / esp; o = nd.find_objects(E['tumor'].astype(int))[0]; C = tuple(slice(max(0, int(x.start - 17 * mm)), min(n, int(x.stop + 17 * mm))) for x, n in zip(o, v.shape)); org = np.array([c.start for c in C])
    grupos = dict(maxilar=('maxilar',), esfenoides=('esfenoides',), frontal=('frontal',), etmoides=('etmoides', 'celda', 'drenaje')); une = lambda pre: np.any([M for k, M in L.items() if k.startswith(pre)] or [np.zeros(v.shape, bool)], 0); U0 = {k: une(p) for k, p in grupos.items()}
    con = U0['maxilar'].any() and any(k.startswith('ojo') for k in L); refl = lambda M, **k: espejo(M, C=C, **k); hueso0 = (v > 200) | (X['pared'] & (v > 60)); Hm, Rm, vm, Tm = refl(hueso0), refl(X['R']), refl(v, cval=-1000.), refl(E['tumor'])
    if con:
        p = np.argwhere(U0['maxilar']) - org; zp, yp, ya, zt = np.percentile(p[:, 2], .5), np.percentile(p[:, 1], 2), np.percentile(p[:, 1], 98), np.percentile(p[:, 2], 99.5); orb = np.zeros(v.shape, bool)
        for k in ('izq', 'der'):                                               # órbita: envoltura del ojo y el nervio óptico
            M = np.zeros(v.shape, bool)
            for c, r in ((f'ojo_{k}', 2.5), (f'optico_{k}', 3.5)):
                if c in L: M |= nd.binary_dilation(L[c], iterations=int(r * mm))
            if M.any(): o = nd.find_objects(M.astype(int))[0]; orb[o] |= convex_hull_image(M[o])
        orb = orb[C]
    U = {k: M[C] | refl(M) for k, M in U0.items()}; mx = U['maxilar']                # la anatomía propia y, donde el tumor la borró, la del otro lado
    T, sec, w, pared, cab, R, ter = (M[C] for M in (E['tumor'], E['sec'], X['w'], X['pared'], X['cab'], X['R'], X['ter'])); v = v[C]; H = hueso0[C]; dT = dist(T, esp); dHm = dist(Hm, esp); prof = dist(~T, esp)
    Yi, Zi = np.arange(v.shape[1])[None, :, None], np.arange(v.shape[2])[None, None]; n0 = espejo.w; med = ((np.arange(v.shape[0])[:, None, None] + org[0]) * n0[0] + (Yi + org[1]) * n0[1] + (Zi + org[2]) * n0[2] - espejo.o @ n0 / 2).astype(np.float32) * esp
    vol = T.sum() * esp ** 3; P = np.argwhere(T & (prof < 1.5 * esp)); inf = dict(datos); cen = np.argwhere(T).mean(0); inf['volumen_ml'] = round(float(vol / 1000), 1); av = []
    q = P[np.random.default_rng(0).permutation(len(P))[:1200]].astype(float); inf['mayor_mm'] = round(float(np.sqrt(((q[:, None] - q[None]) ** 2).sum(-1).max()) * esp + esp)); inf['medidas_mm'] = [round(float(x * esp)) for x in np.ptp(P, 0) + 1]   # ancho, largo, alto
    lat = med[T]; l = 1 if lat.mean() > 0 else -1; inf['lado'] = 'der' if l > 0 else 'izq'; inf['cruza_ml'] = round(float((lat * l < -3).sum() * esp ** 3 / 1000), 1); inf['con_anatomia'] = bool(con)
    # cerebro: partes blandas profundas por encima y por detrás de los senos
    bl = (w > 0) & (w < 90) & ~pared & ~T & cab; bl &= ~orb & ((Zi > zt + 8 * mm) | (Yi < yp - 6 * mm) & (Zi > zt - 6 * mm)) if con else Zi > cen[2] + 4 * mm
    lab, n = nd.label(dist(~bl, esp) > 3); t = np.bincount(lab.ravel()); t[0] = 0; cer = crecer(bl, lab == t.argmax(), 3 * mm + 1) if n and t.max() * esp ** 3 > 2500 else np.zeros(T.shape, bool)
    # --- paredes que deberían estar (las del otro lado) y no están: ni hueso ni lámina tenue a 2 mm ---
    gm = nd.maximum_filter(dist(~Hm, esp), int(2 * mm) | 1) * 2; esperada = Hm & (dT < 2.2) & cab & (abs(med) > 2.5) & (dist(Tm, esp) > 2); m = datos['centro'] if not datos['osea'] else 45; pico = lambda k: nd.maximum_filter(R, int(k * mm) | 1)
    er = esperada & (Rm > 120) & (pico(4.2) < m + np.maximum(25, .25 * (Rm - m))) if not datos['osea'] else np.zeros_like(T)
    nuevo = H & (dT < 1.8) & (dHm > 1.9) & ~T; dn = dist(nuevo, esp); corrida = esperada & (pico(3) < m + np.maximum(25, .4 * (Rm - m))) & (dn < 7) & (prof > esp) if not datos['osea'] else np.zeros_like(T); er &= ~(corrida & (dn < 5))
    lb, n = nd.label(nd.binary_dilation(er)); er &= np.isin(lb, np.flatnonzero(np.bincount(lb[er], weights=esp ** 3 / np.maximum(gm[er], esp), minlength=n + 1) / 100 > .12))
    inf['hueso'] = dict(esperada_cm2=round(area(esperada, gm, esp), 1), falta_cm2=round(area(er, gm, esp), 1), corrida_cm2=round(area(corrida, gm, esp), 1), zonas=[]); inf['hueso']['expandido_cm2'] = round(area(nuevo & (dHm > 2.4) & (dist(ter, esp) > 1.2), np.maximum(2 * nd.maximum_filter(dist(~H, esp), int(2 * mm) | 1), esp), esp), 1); inf['fuera_ml'] = round(float((T & (dist(ter, esp) > 2.5)).sum() * esp ** 3 / 1000), 1)
    resto = H & (dHm < 2) & (nd.uniform_filter(T.astype(np.float32), int(4 * mm) | 1) > .62); inf['hueso']['restos_cm2'] = round(area(resto, gm, esp), 1)
    if con:
        fuera = cab & ~orb & ~cer & (w > -200) & ~H; base = {'orbita': orb & ~H, 'craneo': cer, 'paladar': fuera & (Zi < zp - 2 * mm) & (Yi > yp) & (Yi < ya + 4 * mm), 'mejilla': fuera & (Yi > ya - 12 * mm) & (abs(med) > 14) & (w < -30) & (Zi < zt), 'posterior': fuera & (Yi < yp + 5 * mm) & (abs(med) > 13) & (Zi < zt + 2 * mm) & ~mx}
        Q = np.stack([dist(base[k], esp) if k != 'interna' else np.full(T.shape, 4.5, np.float32) for k in REG]).argmin(0); erz = {}
        for i, k in enumerate(REG):
            z = er & (Q == i); a, e = area(z, gm, esp), area(esperada & (Q == i), gm, esp)
            if e > .3: inf['hueso']['zonas'].append(dict(zona=k, falta_cm2=round(a, 1), total_cm2=round(e, 1), corrida_cm2=round(area(corrida & (Q == i), gm, esp), 1), **({'punto': centro(z) + org} if a > .12 else {})))
    # --- hueso engrosado en contacto con la lesión, comparado con el otro lado ---
    esq = lambda M: nd.maximum_filter(dist(~M, esp), int(2 * mm) | 1) * 2 * M; Th = esq(v > 260); To = nd.maximum_filter(esq(vm > 260), int(5 * mm) | 1); hi = (Th > np.maximum(2.6, To + 1.4)) & (dT < 5) & ~T & cab if not datos['osea'] else np.zeros_like(T)
    lb, n = nd.label(nd.binary_closing(hi)); t = np.bincount(lb.ravel()); t[0] = 0; hi &= np.isin(lb, np.flatnonzero(t * esp ** 3 > 25)); inf['hiperostosis'] = None
    if hi.any(): k = lb == np.argmax(np.bincount(lb[hi])); p = centro(k & hi); inf['hiperostosis'] = dict(espesor_mm=round(float(Th[k & hi].max()), 1), otro_mm=round(float(To[tuple(p.astype(int))]), 1), focos=int(len(np.unique(lb[hi]))), parte=round(float(hi.sum() / max(1, (H & (dT < 3)).sum())), 2), punto=p + org)
    # --- contenido ---
    I = prof > 1.6 * esp; I = I & T if (I & T).sum() > 200 else T; z = v[I & ~sec & (v < 160) & (v > -60)]; cal = T & (v > max(170, datos['centro'] + 5 * datos['ruido'])) & (dHm > 1.8) & I if not datos['osea'] else np.zeros_like(T); lb, n = nd.label(cal); t = np.bincount(lb.ravel()); t[0] = 0; cal = np.isin(lb, np.flatnonzero(t * esp ** 3 > 2))
    J = T & (prof > 2.6); g = nd.gaussian_filter(v, 1.6 * mm); inf.update(uh=round(float(z.mean() if len(z) and not datos['osea'] else v[I].mean())), heterogeneidad=round(float(g[J & (v < 160)].std())) if J.sum() * esp ** 3 > 300 and not datos['osea'] else None, calcificacion=None, sec_ml=round(float(sec.sum() * esp ** 3 / 1000), 1), calibrada=bool(calibrada))
    if datos['osea']: inf['densidad_osea'] = dict(p10=round(float(np.percentile(v[I], 10))), p90=round(float(np.percentile(v[I], 90))))
    if cal.any(): inf['calcificacion'] = dict(ml=round(float(cal.sum() * esp ** 3 / 1000), 2), max_uh=round(float(v[cal].max())), focos=int(len(np.unique(lb[cal]))), central=bool(prof[cal].mean() > 3), punto=centro(cal) + org)
    if cer.any() and not datos['osea']: inf['cerebro_uh'] = round(float(np.median(v[cer])))
    sup = nd.binary_dilation(T, iterations=2) & ~T; tot = max(1, sup.sum()); inf['limites'] = {k: round(100 * float((sup & M).sum() / tot)) for k, M in (('aire', w < -250), ('hueso', H & (w >= -250)), ('grasa', (w < -30) & (w >= -250) & ~H), ('blando', (w >= -30) & ~H))}
    # --- vecinos: contacto sin hueso en el medio ---
    V = inf['vecinos'] = {}; muro = H | (R > 75); libre = nd.binary_dilation(T, iterations=int(round(1.8 * mm)), mask=~muro | T)
    if cer.any() and dT[cer].min() < 12: c = libre & cer & ~T; V['cerebro'] = dict(contacto_cm2=round(float(c.sum() * esp ** 3 / 180), 1), mm=round(max(0, float(dT[cer].min()) - esp), 1), **({'punto': centro(c) + org} if c.any() else {}))
    if con:
        o = orb & (med * l > 0); a = T & o & (dist(~o, esp) > 1.2) & (dist(ter, esp) > 1.5); c = libre & o & ~T & (w > -250); V['orbita'] = dict(adentro_ml=round(float(a.sum() * esp ** 3 / 1000), 1), contacto_cm2=round(float(c.sum() * esp ** 3 / 180), 1), **({'punto': centro(a if a.any() else c) + org} if a.any() or c.any() else {}))
        for k in ('optico', 'carotida'):
            for s in ('der', 'izq'):
                q = np.any([M[C] for x, M in L.items() if x.startswith(k) and x.endswith(s)] or [np.zeros(T.shape, bool)], 0)
                if q.any() and (d := float(dT[q].min())) < 12: V[f'{k}_{s}'] = dict(mm=round(max(0, d - esp), 1), estimada=k == 'carotida', punto=centro(q & (dT <= d + .3)) + org)
        q = next((M for x, M in L.items() if x.startswith('maxint') and x.endswith('der' if l > 0 else 'izq')), None); q = q[C] if q is not None else None
        if q is not None and q.any(): p = np.argwhere(q); p = p[abs(med[q]) <= np.percentile(abs(med[q]), 25)].mean(0); b = bola(T.shape, [p], 4.5, esp) & ~H; mb = bola(X['w'].shape, [espejo.S @ (p + org) + espejo.o], 4.5, esp) & ~hueso0; V['pterigopalatina'] = dict(ocupada=round(100 * float(T[b].mean())), grasa=round(100 * float((w[b] < -25).mean())), grasa_otro=round(100 * float((X['w'][mb] < -25).mean())) if mb.any() else None, punto=p + org) if b.any() else V.get('pterigopalatina', dict(ocupada=0))
        # --- dónde está ---
        reg = [('maxilar', mx), ('esfenoides', U['esfenoides']), ('frontal', U['frontal']), ('olfatoria', (abs(med) < 7) & (Zi > zt - 6 * mm) & (Yi > yp) & cab), ('etmoides', U['etmoides']), ('nasofaringe', (abs(med) < 19) & (Yi < yp - 1 * mm) & (Zi < zt - 4 * mm)), ('nasal', (abs(med) < 19) & (Yi >= yp - 1 * mm) & (Zi > zp - 4 * mm) & (Zi < zt + 4 * mm))]
        u = T & ~sec; resta = u.copy(); f = {}; peso = dist(~T, esp); hondo = u & (peso > .8 * peso[u].max()); voto = {}
        for k, M in reg: a = nd.binary_dilation(M, iterations=int(1.5 * mm)) & resta; resta &= ~a; f[k] = float(a.sum()) / max(1, u.sum()); voto[k] = int((a & hondo).sum())
        inf['fuera_senos'] = round(100 * float(resta.sum()) / max(1, u.sum())); inf['lugar'] = [dict(zona=k, parte=round(100 * x)) for k, x in sorted(f.items(), key=lambda x: -x[1]) if x > .04]; inf['epicentro'] = max(voto, key=lambda k: (voto[k], f[k]))
        inf['senos_ocupados'] = [dict(zona=k, parte=round(100 * float((I & (w > -300)).sum() / I.sum())), tumor=round(100 * float((I & T).sum() / I.sum()))) for k, M in U.items() if (I := M & (med * l > 0)).sum() * esp ** 3 > 300]
    p = np.round(cen).astype(int); inf['punto'] = (cen if T[tuple(p)] else centro(T)) + org; inf['profundo'] = np.array(np.unravel_index(np.argmax(np.where(sec, 0, prof * T)), T.shape), float) + org
    if grueso > 1.5: av.append(f"Los cortes son de {str(round(grueso, 1)).replace('.', ',')} mm: en láminas finas (papirácea, cribosa) una falta de hueso puede ser aparente.")
    if not con: av.append('Sin la segmentación de los senos no se puede decir qué pared falta ni la distancia a la órbita, el nervio óptico o la carótida. Tocá primero Segmentar y buscar el drenaje frontal.')
    for k, M in (('erosion', er), ('hiper', hi)): E[k] = np.zeros_like(E['tumor']); E[k][C] = M
    inf['avisos'] = av; return E, inf

# ---------- Entrada y salida ----------
def leer_vrseg(b):
    b = bytes(b); b = gzip.decompress(b) if b[:2] == b'\x1f\x8b' else b; n = struct.unpack('<I', b[4:8])[0]; cab, d = json.loads(b[8:8 + n]), b[8 + n:]
    if 'previo' not in cab: return cab, d
    p = cab.pop('previo'); cab.pop('tumor', None)                               # ya tenía un tumor marcado: se vuelve a la segmentación de antes
    if not p: return None, None
    cab['etiquetas'] = p['etiquetas']; cab['estructuras'] = [e for e in cab['estructuras'] if not e['clave'].startswith('tumor')]
    for k, c in cab.get('cirugia', {}).items(): c['desde'] = p['desde'][k]
    return cab, d[:p['largo']]

GRUPOS = [('tumor', 'tumor', 'Lesión marcada', 'ff3d5a'), ('tumor_sec', 'sec', 'Zona menos densa de la lesión', 'ffb3a0'), ('tumor_erosion', 'erosion', 'Pared ósea que falta', 'ffe600'), ('tumor_hiper', 'hiper', 'Hueso engrosado', '3df0ff')]

def guardar(E, inf, esp, a_lps, d, cab, datos):
    """Agrega las estructuras del tumor a una segmentación existente (cab, datos) o arma una nueva. d: esquina de la caja en la grilla de etiquetas."""
    lps = lambda p: (np.c_[p, np.ones(len(p))] @ a_lps.T)[:, :3]; blob = bytearray(datos or b''); cab = json.loads(json.dumps(cab)) if cab else dict(version=1, esp=float(esp), estructuras=[], drenaje={}, celdas=[], avisos=[])
    blob.extend(b'\0' * (-len(blob) % 4))
    def meter(a): i = len(blob); b = a.tobytes(); blob.extend(b); blob.extend(b'\0' * (-len(b) % 4)); return [i, int(a.size)]
    if 'etiquetas' in cab: dv = np.array(cab['etiquetas']['dims']); i, n = cab['etiquetas']['datos']; V = np.frombuffer(datos, np.uint8, n, i).reshape(dv, order='F')
    else: dv = np.zeros(3, int); V = None
    cab['previo'] = dict(etiquetas=cab['etiquetas'], largo=len(datos), desde={k: c['desde'] for k, c in cab.get('cirugia', {}).items()}) if V is not None else None
    hay = np.argwhere(np.any([E[k] for _, k, _, _ in GRUPOS], 0)); a = np.minimum(0, d + hay.min(0) - 2) if V is not None else d + hay.min(0) - 2; b = np.maximum(dv, d + hay.max(0) + 3) if V is not None else d + hay.max(0) + 3
    G = np.zeros(b - a, np.uint8)
    if V is not None: G[tuple(slice(-x, -x + n) for x, n in zip(a, dv))] = V
    libres = [i for i in range(1, 63) if i not in {e['id'] for e in cab['estructuras']}]
    for clave, k, nom, color in GRUPOS:
        M = E[k]
        if not M.any() or not libres: continue
        i = libres.pop(0); p = np.argwhere(M) + d - a; p = p[np.all((p >= 0) & (p < G.shape), 1)]
        G[tuple(p.T)] = i; o = nd.find_objects(M.astype(int))[0]; o = tuple(slice(max(0, s.start - 3), s.stop + 3) for s in o); volu = M.sum() * esp ** 3
        F = M if k in ('tumor', 'sec') else nd.binary_dilation(M); f = nd.gaussian_filter(np.pad(F[o].astype(np.float32), 1), .8 if k in ('tumor', 'sec') else .6); W, C, _, _ = marching_cubes(f, .45 if f.max() > .5 else f.max() / 2, step_size=2 if volu > 60000 else 1); W = lps(W - 1 + [s.start for s in o]); lo, hi = W.min(0), W.max(0)
        cab['estructuras'].append(dict(id=i, clave=clave, nombre=nom, grupo=nom, color=color, confianza='media', volumen_ml=round(float(volu / 1000), 2), lo=lo.tolist(), hi=hi.tolist(), v=meter(np.round((W - lo) / np.maximum(hi - lo, 1e-6) * 65535).astype('<u2')), c=meter(C.astype('<u4'))))
    M = a_lps.copy(); M[:3, 3] = lps((a - d)[None].astype(float))[0]; cab['etiquetas'] = dict(dims=[int(x) for x in G.shape], matriz=M[:3].ravel().tolist(), datos=meter(np.asfortranarray(G).ravel('F')))
    for c in cab.get('cirugia', {}).values(): c['desde'] = [int(x - y) for x, y in zip(c['desde'], a)]
    def pasar(o):
        if isinstance(o, dict): return {k: pasar(x) for k, x in o.items()}
        if isinstance(o, list): return [pasar(x) for x in o]
        return lps(o[None])[0].round(2).tolist() if isinstance(o, np.ndarray) else o.item() if isinstance(o, np.generic) else o
    cab['tumor'] = pasar(inf); j = json.dumps(cab, ensure_ascii=False).encode(); j += b' ' * (-(8 + len(j)) % 4); return b'VSEG' + struct.pack('<I', len(j)) + j + bytes(blob), cab

def hacer(q, matriz, lo, hi, sem, neg, tol=1., fuga=1.5, previo=None, grueso=1., calibrada=True, avance=lambda *a: None, memoria=None):
    """q: vóxeles 0 a 255 entre lo y hi. matriz: ijk → LPS. sem, neg: puntos en LPS (mm). previo: .vrseg del mismo estudio, sin tumor."""
    memoria = {} if memoria is None else memoria; avance('preparar'); sem, neg = np.atleast_2d(np.asarray(sem, float)), np.asarray(neg, float).reshape(-1, 3); cab, datos = leer_vrseg(previo) if previo is not None else (None, None)
    if cab: M0 = np.vstack([np.reshape(cab['etiquetas']['matriz'], (3, 4)), [0, 0, 0, 1]]); esp = float(np.linalg.norm(M0[:3, 0]))
    else: esp = .6; M0 = np.eye(4); M0[:3, :3] = D3 * esp; M0[:3, 3] = memoria.setdefault('origen', sem[0])
    A = np.vstack([np.reshape(matriz, (3, 4)), [0, 0, 0, 1]]); Ai = np.linalg.inv(A); I0 = np.linalg.inv(M0); aG = lambda p: (np.c_[p, np.ones(len(p))] @ I0.T)[:, :3]; s, n = aG(sem), aG(neg)
    if np.ptp(s, 0).max() * esp > 90: raise Aviso('Los puntos están demasiado separados para ser una sola lesión.')
    clave = (len(datos) if cab else 0, esp)
    if memoria.get('clave') == clave and np.all((s - memoria['d']) * esp > 40) and np.all((memoria['d'] + memoria['dims'] - s) * esp > 40): d, dims, v, espejo, L, sim = (memoria[k] for k in ('d', 'dims', 'v', 'espejo', 'L', 'sim'))
    else:
        c = np.round(s.mean(0)); eq = np.array([[a, b, e] for a in (0, q.shape[0] - 1) for b in (0, q.shape[1] - 1) for e in (0, q.shape[2] - 1)], float); eq = aG(eq @ A[:3, :3].T + A[:3, 3]); h = np.array([64, 54, 54]) / esp + np.ptp(s, 0) / 2
        T = np.eye(4); T[:3, 3] = c - h; w, nor, sim = plano_medio(q, Ai, M0 @ T, esp, 2 * h, s.mean(0) - c + h); xm = c[0] - h[0] + w[0]      # la caja se centra en el plano medio, para tener los dos lados
        a = np.floor(np.maximum(eq.min(0), [xm - h[0], *(c - h)[1:]])).astype(int); b = np.ceil(np.minimum(eq.max(0) + 1, [xm + h[0], *(c + h)[1:]])).astype(int); d, dims = a, b - a
        if (dims < 40).any(): raise Aviso('El punto quedó fuera del estudio.')
        T = np.eye(4); T[:3, 3] = d; K = Ai @ M0 @ T; v = nd.affine_transform(q, K[:3, :3], K[:3, 3], output_shape=tuple(dims), output=np.float32, order=1, cval=0) * (hi - lo) / 255 + lo; np.maximum(v, -1000, out=v); espejo = Espejo(w + c - h - d, nor); L = {}
        if cab:
            i, k = cab['etiquetas']['datos']; g = np.frombuffer(datos, np.uint8, k, i).reshape(cab['etiquetas']['dims'], order='F'); u = np.zeros(dims, np.uint8); x0, x1 = np.maximum(d, 0), np.minimum(d + dims, g.shape)
            if (x1 > x0).all(): u[tuple(slice(p, r) for p, r in zip(x0 - d, x1 - d))] = g[tuple(slice(p, r) for p, r in zip(x0, x1))]
            L = {e['clave']: u == e['id'] for e in cab['estructuras'] if (u == e['id']).any()}
        memoria.update(clave=clave, d=d, dims=dims, v=v, espejo=espejo, L=L, sim=sim)
    avance('tumor'); E, info, X = segmentar(v, esp, list(s - d), list(n - d), tol, fuga, L, espejo)
    avance('hueso'); E, info = analizar(v, esp, E, X, L, espejo, info, grueso, calibrada); info['simetria'] = round(sim, 2); info['marcas'] = dict(dentro=sem.tolist(), fuera=neg.tolist(), tol=tol, fuga=fuga)
    if sim < .8: info['avisos'].append('La cara es asimétrica o está cortada: la comparación con el otro lado es menos confiable.')
    T = np.eye(4); T[:3, 3] = d; return guardar(E, info, esp, M0 @ T, d, cab, datos) + (E, d)
