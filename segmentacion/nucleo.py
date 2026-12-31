"""Núcleo de la segmentación: lo usan segmentar.py (computadora) y el botón Segmentar del visor (navegador, con Pyodide).
Solo depende de numpy, scipy y scikit-image. Las redes se corren afuera: `correr(red, parche)` devuelve una matriz (clases, z, y, x)."""
import gzip, json, struct
import numpy as np, scipy.ndimage as nd
from skimage.feature import peak_local_max
from skimage.graph import MCP_Geometric
from skimage.measure import marching_cubes
from skimage.morphology import convex_hull_image
from skimage.segmentation import watershed
import ifac, medidas, via

class Aviso(Exception): pass                                                   # error que se le muestra a la persona

# Redes de TotalSegmentator (Apache 2.0). La salida es [máximo del resto, clase 1, clase 2...] para `clases`.
# espaciado y parche en z, y, x; norma: mínimo, máximo, media y desvío de entrenamiento; caja: mm alrededor de la fosa nasal en x, y, z.
REDES = {
    'cavidades': dict(espaciado=(1., .75, .75), norma=(-1024., 822., -304.76422640124446, 441.19350785444936), clases=(11, 14, 15), total=20, caja=None),
    'vasos': dict(espaciado=(1., .75, .75), norma=(-1021., 1901., 380.5330101935257, 628.3289942901748), clases=(9, 10), total=13, caja=((-52, 52), (-72, 0), (-35, 38))),
    'orbita': dict(espaciado=(.85, .4725, .4725), norma=(-46., 2050., 775.4966430664062, 490.29779052734375), clases=(2, 10, 11, 19, (3, 4, 5, 6, 7, 8, 9, 12, 13, 14, 15, 16, 17, 18)), total=20, caja=((-62, 62), (-50, 48), (0, 58))),
    'senos': dict(espaciado=(.5, .5, .5), norma=(-1000., 1736., 119.96784973144531, 413.06195068359375), clases=(1, 5, 6), total=8, caja=((-62, 62), (-72, 48), (-35, 70)))}
PARCHE = (80, 128, 128)

def remuestrear(q, matriz, esp, relleno=-1000.):
    """Voxeles (i, j, k) + matriz ijk→LPS a una grilla isotrópica derecha: x hacia la derecha del paciente, y adelante, z arriba."""
    A = np.asarray(matriz, float).reshape(3, 4); D = np.diag([-1., -1, 1]); R = D @ A[:, :3]; o = D @ A[:, 3]
    e = np.array([[a, b, c] for a in (0, q.shape[0] - 1) for b in (0, q.shape[1] - 1) for c in (0, q.shape[2] - 1)]) @ R.T + o
    lo, hi = e.min(0), e.max(0); n = np.maximum(1, np.round((hi - lo) / esp).astype(int) + 1); I = np.linalg.inv(R)
    M = np.eye(4); M[:3, :3] = D * esp; M[:3, 3] = D @ lo
    return nd.affine_transform(q, I * esp, I @ (lo - o), output_shape=tuple(n), output=np.float32, order=1, mode='constant', cval=relleno), M

def _zoom(a, n): return nd.zoom(a, [x / y for x, y in zip(n, a.shape)], order=1, mode='nearest', grid_mode=True)

async def red(nombre, c, esp, correr, avance, parche=PARCHE):
    r = REDES[nombre]; lo, hi, me, de = r['norma']; x = ((np.clip(c, lo, hi) - me) / de).astype(np.float32).transpose(2, 1, 0)
    forma = [max(1, int(round(n * esp / e))) for n, e in zip(x.shape, r['espaciado'])]; orig = x.shape; x = _zoom(x, forma)
    pad = [max(0, p - n) for p, n in zip(parche, x.shape)]; ini = [p // 2 for p in pad]; x = np.pad(x, [(i, p - i) for i, p in zip(ini, pad)])
    pasos = []
    for n, p in zip(x.shape, parche): k = int(np.ceil((n - p) / (p * .5))) + 1; pasos.append([int(round((n - p) * i / max(1, k - 1))) for i in range(k)])
    g = [np.exp(-.5 * ((np.arange(p) - (p - 1) / 2) / (p / 8)) ** 2) for p in parche]; G = np.maximum(g[0][:, None, None] * g[1][:, None] * g[2], 1e-4).astype(np.float32)
    S = np.zeros((len(r['clases']) + 1,) + x.shape, np.float32); W = np.zeros(x.shape, np.float32); T = [(a, b, d) for a in pasos[0] for b in pasos[1] for d in pasos[2]]
    for i, (a, b, d) in enumerate(T):
        avance(nombre, i, len(T)); s = (slice(a, a + parche[0]), slice(b, b + parche[1]), slice(d, d + parche[2]))
        S[(slice(None),) + s] += (await correr(nombre, np.ascontiguousarray(x[s]))) * G; W[s] += G
    S /= W; S = S[(slice(None),) + tuple(slice(i, i + n) for i, n in zip(ini, forma))]
    mejor = _zoom(S[0], orig); out = np.zeros(orig, np.uint8)
    for k, cl in enumerate(r['clases']): z = _zoom(S[k + 1], orig); m = z > mejor; out[m] = cl if np.isscalar(cl) else cl[0]; mejor[m] = z[m]
    return out.transpose(2, 1, 0)

async def redes(v, esp, correr, avance, parche=PARCHE):
    """Ubica la cara y corre las cuatro redes. Devuelve la esquina, el fin de la caja y las etiquetas."""
    hueso = np.argwhere(v[::4, ::4, ::4] > 350) * 4
    if not len(hueso): raise Aviso('No reconocí hueso en el estudio.')
    N = np.array(v.shape); x, y = np.median(hueso[:, 0]), np.percentile(hueso[:, 1], 99.8); corte = lambda a, b: tuple(slice(*t) for t in zip(a, b))
    l0 = np.maximum(0, np.array([x - 45 / esp, y - 110 / esp, 0])).astype(int); h0 = np.minimum(N, np.array([x + 45 / esp, y + 35 / esp, N[2]])).astype(int)
    q = await red('cavidades', v[corte(l0, h0)], esp, correr, avance, parche); w = np.argwhere(np.isin(q, (14, 15)))
    if len(w) * esp ** 3 < 3000: raise Aviso('No reconocí la fosa nasal. ¿La TC incluye los senos?')
    c = np.median(w, 0) + l0; caja = lambda r: (np.clip(c + np.array(r)[:, 0] / esp, 0, N).astype(int), np.clip(c + np.array(r)[:, 1] / esp, 0, N).astype(int))
    lo, hi = caja(((-62, 62), (-72, 48), (-35, 95))); S = {}; todo = np.zeros(v.shape, np.uint8); todo[corte(l0, h0)] = q; S['cavidades'] = todo[corte(lo, hi)].copy()
    for k in ('vasos', 'orbita', 'senos'):
        a, b = caja(REDES[k]['caja']); todo[:] = 0; todo[corte(a, b)] = await red(k, v[corte(a, b)], esp, correr, avance, parche); S[k] = todo[corte(lo, hi)].copy()
    return lo, hi, S

# ---------- Celdas de aire ----------
def cuencas(L, corte, prof, techo=-350):
    """Cuencas de aire. Dos cuencas son la misma celda si el paso entre ellas es aire franco (< corte)."""
    m, n = nd.label((L == nd.minimum_filter(L, 3)) & (L < -450), np.ones((3, 3, 3))); w = watershed(L, m, mask=L < techo)
    fondo = np.r_[0, nd.minimum(L, w, np.arange(1, n + 1))]; pasos = []
    for ax in range(3):
        a, l = np.moveaxis(w, ax, 0), np.moveaxis(L, ax, 0); A, B = a[:-1], a[1:]; M = (A != B) & (A > 0) & (B > 0)
        pasos.append(np.c_[np.minimum(A[M], B[M]), np.maximum(A[M], B[M]), np.maximum(l[:-1][M], l[1:][M])])
    P = np.concatenate(pasos); P = P[np.argsort(P[:, 2], kind='stable')]
    _, i = np.unique(P[:, 0].astype(np.int64) * (n + 1) + P[:, 1].astype(np.int64), return_index=True); P = P[np.sort(i)]
    pad = np.arange(n + 1)
    def r(x):
        while pad[x] != x: pad[x] = pad[pad[x]]; x = pad[x]
        return x
    for x, y, h in P:
        x, y = r(int(x)), r(int(y))
        if x != y and (h < corte or h - max(fondo[x], fondo[y]) < prof): pad[y] = x; fondo[x] = min(fondo[x], fondo[y])
    _, inv = np.unique([r(x) for x in range(n + 1)], return_inverse=True); return inv[w]

def unir(pad, x):
    while pad[x] != x: pad[x] = pad[pad[x]]; x = pad[x]
    return x

def cresta(v, s):
    """Cuánto se parece cada vóxel a una lámina brillante (pared ósea fina): menor autovalor del hessiano, con el signo cambiado."""
    xx, yy, zz, xy, xz, yz = (nd.gaussian_filter(v, s, order=o) for o in ((2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1)))
    q = (xx + yy + zz) / 3; a, b, c = xx - q, yy - q, zz - q; p = np.sqrt(np.maximum((a * a + b * b + c * c + 2 * (xy * xy + xz * xz + yz * yz)) / 6, 1e-9))
    r = np.clip((a * (b * c - yz * yz) - xy * (xy * c - yz * xz) + xz * (xy * yz - b * xz)) / (2 * p ** 3), -1, 1)
    return np.maximum(0, -(q + 2 * p * np.cos(np.arccos(r) / 3 + 2 * np.pi / 3))) * s * s

def ruido(v, esp, zt):
    """Volumen y umbral de pared para buscar celdas veladas. En una TC ruidosa el grano del cerebro parece pared: se suaviza y se sube el umbral hasta que deje de parecerlo."""
    c = nd.gaussian_filter(v, .45 / esp); c = (c > -20) & (c < 125); c[:, :, :int(zt + 3 / esp)] = 0; q = nd.distance_transform_edt(c) * esp > 4
    if q.sum() * esp ** 3 < 5000: return v, 90
    s = float(v[q].std()); v = nd.gaussian_filter(v, min(.9, .3 + s / 90)) if s > 12 else v
    V = np.maximum(v, -150); return v, max(90, float(np.percentile((nd.gaussian_filter(V, .5) + 2 * cresta(V, .48 / esp))[q], 99.5)))

def velados(v, esp, caja, orbita, nas, umbral=90):
    """Celdas sin aire: compartimientos de densidad de partes blandas rodeados de pared ósea. Devuelve etiquetas (0 = nada) y las paredes."""
    out, pared = np.zeros(v.shape, np.int32), np.zeros(v.shape, bool); o = nd.find_objects(caja.astype(int))
    if not o: return out, pared
    s = o[0]; mm = 1 / esp; u = v[s]; V = np.maximum(u, -150); g = nd.gaussian_filter(V, .5); R = g + 2 * cresta(V, .48 * mm)
    pared[s] = (R > umbral) & (u > -250); blando = (R < umbral) & (u > -250) & ~orbita[s] & caja[s]
    D = nd.distance_transform_edt(blando) * esp; Ds = nd.gaussian_filter(D, .6); P = peak_local_max(Ds, min_distance=2, threshold_abs=.8, exclude_border=False); n = len(P)
    if not n: return out, pared
    m = np.zeros(D.shape, int); m[tuple(P.T)] = np.arange(1, n + 1); w = watershed(-Ds, m, mask=blando); alto = np.r_[0, nd.maximum(Ds, w, np.arange(1, n + 1))]; pasos = []
    for ax in range(3):                                                     # dos compartimientos son uno si el paso es casi tan ancho como el menor
        a, d = np.moveaxis(w, ax, 0), np.moveaxis(Ds, ax, 0); q = (a[:-1] != a[1:]) & (a[:-1] > 0) & (a[1:] > 0); pasos.append(np.c_[a[:-1][q], a[1:][q], np.minimum(d[:-1][q], d[1:][q])])
    pasos = np.concatenate(pasos); pad = np.arange(n + 1)
    for x, y, h in pasos[np.argsort(-pasos[:, 2], kind='stable')]:
        x, y = unir(pad, int(x)), unir(pad, int(y))
        if x != y and h > .75 * min(alto[x], alto[y]): pad[y] = x; alto[x] = max(alto[x], alto[y])
    w = np.unique(np.array([unir(pad, x) for x in range(n + 1)])[w], return_inverse=True)[1].reshape(D.shape); n = w.max() + 1
    W = watershed(g, w, mask=(g < 230) & (u > -300)); W[nd.distance_transform_edt(w == 0) * esp > 1] = 0   # hasta la pared
    mx = nd.maximum_filter(g, 5); cerca_nariz = nd.binary_dilation(nas[s], iterations=2); aire = (u < -400) & cerca_nariz; prof = np.r_[0, nd.maximum(D, W, np.arange(1, n))]
    en_orbita = np.bincount(W[nd.binary_dilation(orbita[s], iterations=int(3 * mm))], minlength=n) / np.maximum(1, np.bincount(W.ravel(), minlength=n)); k = 0
    for i, b in enumerate(nd.find_objects(W), 1):
        if b is None or any(t.start <= 1 or t.stop >= l - 1 for t, l in zip(b, W.shape)) or prof[i] < 1.4 or en_orbita[i] > .6: continue
        b = tuple(slice(max(0, t.start - 4), t.stop + 4) for t in b); M = W[b] == i
        if M.sum() * esp ** 3 < 40: continue
        hu = float(np.median(u[b][M])); borde = nd.binary_dilation(M, iterations=2) & ~nd.binary_dilation(M)
        if 5 < hu < 130 and (mx[b][borde] > hu + 50).mean() > .7 and aire[b][borde].mean() < .25: k += 1; out[s][b][M] = k
    return out, pared

def camino(C, src, dst):
    m = MCP_Geometric(C); cost, _ = m.find_costs(np.argwhere(src), np.argwhere(dst), find_all_ends=False); D = np.argwhere(dst)
    return np.array(m.traceback(tuple(D[np.argmin(cost[dst])])))

def suavizar(p, s=2.):
    q = nd.gaussian_filter1d(p.astype(float), s, axis=0, mode='nearest'); q[0], q[-1] = p[0], p[-1]; return q

LADO = {-1: 'izq', 1: 'der'}; TEXTO = {-1: 'izquierdo', 1: 'derecho'}

def analizar(v, esp, S, grueso=1.):
    """v: TC en la caja facial. S: salidas de las redes. Devuelve máscaras, líneas y avisos."""
    cav, vas, sen, orb = S['cavidades'], S['vasos'], S['senos'], S['orbita']; mm = 1 / esp; X = np.arange(v.shape[0])[:, None, None]; Z = np.arange(v.shape[2])
    E, lineas, avisos, info = {}, {}, [], {}
    if not np.isin(cav, (14, 15)).any(): raise Aviso('No reconocí la fosa nasal. ¿La TC incluye los senos?')
    # cabeza: descarta el aire de afuera y lo que queda fuera de la adquisición
    pad = int(6 * mm); sol = nd.binary_closing(np.pad(v > -300, ((pad, pad), (pad, pad), (0, 0))), iterations=int(3.6 * mm))[pad:-pad, pad:-pad]
    cab = np.stack([nd.binary_fill_holes(sol[:, :, k]) for k in range(v.shape[2])], 2); cab = nd.binary_erosion(cab, np.ones((1, 1, 3)), iterations=int(2.4 * mm))
    nas = np.isin(cav, (14, 15)) & cab; mid = float(np.argwhere(nas)[:, 0].mean())
    # tabique en cada fila: a mitad de camino entre las dos fosas
    izq = np.where(cav == 15, X, -1).max(0).astype(float); der = np.where(cav == 14, X, 9999).min(0).astype(float)
    ok = (izq > 0) & (der < 9999) & (der > izq) & (der - izq < 13 * mm); sep = np.where(ok, (izq + der) / 2, mid)
    if ok.any(): sep = nd.gaussian_filter(sep[tuple(nd.distance_transform_edt(~ok, return_distances=False, return_indices=True))], 3)
    med = (X - sep[None]) * esp                                                # mm hacia la derecha del paciente desde el tabique

    for l in (-1, 1):
        E['ojo_' + LADO[l]] = orb == (11 if l < 0 else 2); E['optico_' + LADO[l]] = orb == (10 if l < 0 else 19)
    # órbitas: envoltura convexa, corte por corte, de ojo, músculos y nervio
    orbita = np.zeros(v.shape, bool)
    for q in (slice(0, int(mid)), slice(int(mid) + 1, None)):
        for y in range(v.shape[1]):
            if np.count_nonzero(orb[q, y]) > 8: orbita[q, y] = convex_hull_image(orb[q, y] > 0)
    yr = np.argwhere(cav == 11)[:, 1].max() if (cav == 11).any() else np.argwhere(nas)[:, 1].min() + 6 * mm   # comienzo de la rinofaringe
    L9 = np.maximum(nd.gaussian_filter(v, .6), -1000); w = cuencas(L9, -900, 100); n0 = w.max() + 1
    # celdas veladas: se suman como cuencas propias
    zt = np.argwhere(sen == 5)[:, 2].max() if (sen == 5).any() else np.argwhere(nas)[:, 2].max() - 11 * mm; zo = max(np.argwhere(orb > 0)[:, 2].max() if (orb > 0).any() else 0, np.argwhere(nas)[:, 2].max()) + 8 * mm; Y = np.arange(v.shape[1])[None, :, None]
    caja = cab & (abs(X - mid) * esp < 38) & (Y > yr - 34 * mm) & (Y < np.argwhere(nas)[:, 1].max() + 4 * mm) & (Z > zt - (14 + 14 * (Y < yr + 6 * mm)) * mm) & (Z < zo) & (sen != 5) & (sen != 6)
    vs, umbral = ruido(v, esp, np.argwhere(nas)[:, 2].max()); craneo = medidas.base_craneo(v, esp, S, cresta); caja &= ~medidas.al_volumen(craneo, craneo['w'] == 1, v.shape) if craneo else True   # adentro del cráneo no hay celdas
    vel, pared = velados(vs, esp, caja, orbita, nas, umbral); q = vel.max()
    if q: c = np.array(nd.center_of_mass(vel > 0, vel, np.arange(1, q + 1))); bien = np.r_[False, (abs(c[:, 0] - mid) * esp < 24) & (c[:, 1] > yr - 16 * mm) & (c[:, 2] > zt - (13 + 9 * (c[:, 1] < yr + 6 * mm)) * mm)]; vel = (np.cumsum(bien) * bien)[vel]
    w = np.where((w == 0) & (vel > 0), vel + n0 - 1, w); n = w.max() + 1; velada = np.arange(n) >= n0
    vol = np.bincount(w.ravel(), minlength=n) * esp ** 3; cen = np.vstack([[0, 0, 0], nd.center_of_mass(w > 0, w, np.arange(1, n))])
    frac = lambda M: np.bincount(w[M], minlength=n) * esp ** 3 / np.maximum(vol, 1e-9)
    far, alto_nariz = frac(nas | (cav == 11)), np.argwhere(nas)[:, 2].max() - 24 * mm   # el aire de la rinofaringe no es esfenoides
    fn, fm, ff, fc = frac(nas), frac(sen == 5), frac(sen == 6), frac(cab)
    libre = np.arange(n) > 0; libre &= (fc > .5) & (fn < .35) & (fm < .2)
    # frontal: celdas que la red reconoce como frontal, de cada lado de su tabique
    fr = {l: np.flatnonzero(libre & (ff > .5) & ((cen[:, 0] - mid) * l > 0)) for l in (-1, 1)}
    # esfenoides: celdas que llegan más atrás que el comienzo de la rinofaringe
    lim = nd.find_objects(w); atras = np.array([9999] + [s[1].start if s else 9999 for s in lim])
    esf = np.flatnonzero(libre & (atras < yr - 3 * mm) & (abs(cen[:, 0] - mid) * esp < 25) & (cen[:, 1] < yr + 9 * mm) & (vol > 60) & (ff < .1) & (far < .3) & (cen[:, 2] > alto_nariz))
    me = np.isin(w, esf); ye = np.percentile(np.argwhere(me)[:, 1], 98) if me.any() else yr + 10 * mm
    if not me.any(): avisos.append('No se reconoció el esfenoides.')
    for l in (-1, 1):
        for t in (0, 1): E['esfenoides_' + ('vel_' if t else '') + LADO[l]] = np.isin(w, [i for i in esf if (cen[i, 0] - mid) * l > 0 and velada[i] == t])
    yf = np.argwhere(sen == 6)[:, 1].min() if (sen == 6).any() else ye + 36 * mm

    # ---------- Drenaje del frontal ----------
    L = nd.gaussian_filter(v, .4); dA = nd.distance_transform_edt(L < -500) * esp
    base = 1 + 40 * np.clip((L + 930) / 700, 0, 3) ** 1.5 + 3 / (dA * mm + .5); dp = nd.distance_transform_edt(~pared) * esp; base = np.where(velada[w], 40 + 60 / (dp + .5), base); base[pared] += 500; base[~cab] = 1e4; base[me] = 1e4   # moco y paredes cuestan mucho más que el aire
    # Frontal de cada lado. Si su vía es amplia el aire se continúa con la fosa nasal, y si está ocupado no hay aire: ahí vale el contorno de la red
    Fr = {}
    for l in (-1, 1):
        F = np.isin(w, fr[l]); R = (sen == 6) & cab & ((X - mid) * l > 0) & ~np.isin(w, fr[-l]); lab, q = nd.label(R)
        if q: R = lab == 1 + np.argmax(np.bincount(lab.ravel())[1:])
        if (R & ~F).sum() * esp ** 3 > max(300, .5 * F.sum() * esp ** 3): F = F | R
        Fr[l] = F if F.any() else None
    ylim = int(ye + .4 * (yf - ye)); ruta = {}; receso = {}; veda = {}; usados = set(esf)
    for l in (-1, 1):
        k = LADO[l]; M = (sen == 5) & ((X - mid) * l > 0); lab, q = nd.label(M)
        if q: M = lab == 1 + np.argmax(np.bincount(lab.ravel())[1:])
        E['maxilar_' + k] = M
        F = Fr[l]
        if F is None: avisos.append(f'Frontal {TEXTO[l]}: no reconocido (ausente o hipoplásico); no se calcula su drenaje.'); continue
        ocupado = float(np.median(L[F])) > -500; usados |= set(fr[l])
        if ocupado: avisos.append(f'Frontal {TEXTO[l]}: parece ocupado; su contorno y su drenaje son aproximados.')
        techo = np.argwhere(M)[:, 2].max() if M.any() else int(np.argwhere(nas)[:, 2].max() - 11 * mm); z0 = max(0, int(techo - 17 * mm))
        for sep_min, aire in ((6, -750), (4, -450), (3, 3000)):              # meato medio; si está ocupado o es angosto, afloja el criterio
            meato = nas & (med * l > sep_min) & (Z > z0) & (Z < techo) & (L < aire); meato[:, :ylim] = 0
            if meato.any(): break
        if not meato.any(): avisos.append(f'Lado {TEXTO[l]}: no se ubicó el meato medio.'); continue
        C = base.copy(); C[(sen == 5)] = 1e4; C[nas & (abs(med) < 6)] = 1e4      # la hendidura olfatoria no es la vía
        C[~F & (med * l < 2.5)] = 1e4; C[:, :ylim] = 1e4; C[Fr[-l] if Fr[-l] is not None else False] = 1e4; C[:, :, :z0] = 1e4; C[meato] = np.minimum(C[meato], base[meato])
        s = np.zeros_like(F); s[np.unravel_index(np.argmax(nd.distance_transform_edt(F) if ocupado else np.where(F, dA, 0)), F.shape)] = 1
        p = camino(C, s, meato); t = tuple(p.T); peor = float(L[t].max()); costo = float(C[t].max())
        z6 = sen[t] == 6; j = int(np.flatnonzero(z6)[-1]) if z6.any() else len(p) // 4   # sale del frontal
        rad = dA[t]; e = max(2, len(p) - 4); est = j + int(np.argmin(rad[j:e])) if e > j else j
        largo = float(np.linalg.norm(np.diff(suavizar(p[j:]), axis=0), axis=1).sum() * esp)
        dudoso = costo > 5e3 or peor > -450 or aire > 0 or ocupado
        info['drenaje_' + k] = dict(largo_mm=round(largo, 1), diametro_min_mm=round(float(2 * rad[est]), 1), ocupacion_max=round(peor), dudoso=bool(dudoso))
        if dudoso: avisos.append(f'Drenaje frontal {TEXTO[l]}: no hay aire continuo en todo el recorrido; el trayecto es dudoso.')
        veda[l] = C >= 1e4; ruta[l] = p; lineas['drenaje_' + k] = suavizar(p); info['drenaje_' + k]['estrecho'] = p[est].tolist()
        # parte del frontal por debajo de su piso = receso
        zp = p[j][2]; bajo = F & (sen != 6) & (Z < zp)
        cerca = np.ones(F.shape, bool); cerca[tuple(p[j:].T)] = 0; cerca = nd.distance_transform_edt(cerca) * esp
        cuenta = np.bincount(w[t], minlength=n) * esp; paso = [i for i in np.flatnonzero(cuenta > 2.4) if i and i not in fr[l] and libre[i]]
        D = (bajo & (cerca < 4) | np.isin(w, paso)) & ((L < -450) | velada[w]) | (cerca < 1.2) & (L < -450) & (sen != 6)
        E['frontal_' + k], E['drenaje_' + k] = F & ~D, D
        receso[l] = (cerca, paso, j)
    # ---------- Celdas etmoidales y del receso, con su nombre ----------
    for l in receso: usados |= set(receso[l][1])
    zmin = min([np.argwhere(E['maxilar_' + LADO[l]])[:, 2].max() for l in (-1, 1) if E['maxilar_' + LADO[l]].any()] or [0]) - 9 * mm
    et = libre & (vol > 15) & (abs(cen[:, 0] - mid) * esp < 24) & (cen[:, 1] > ye - 4 * mm) & (cen[:, 1] < yf + 8 * mm) & (cen[:, 2] > zmin) & (ff < .3)
    for l, (cerca, paso, j) in receso.items(): et |= libre & (vol > 25) & (nd.minimum(cerca, w, np.arange(n)) < 4) & (ff < .5) & (cen[:, 2] > ruta[l][-1][2] + 2 * mm) & ((cen[:, 0] - mid) * l > 0)
    et[list(usados)] = False
    nuevas, info['celdas_receso'], info['lamela_basal'] = ifac.nombrar(dict(esp=esp, w=w, vol=vol, velada=velada, et=et, fr=fr, Fr=Fr, sen=sen, ruta={l: ruta[l][receso[l][2]:] for l in receso}, paso={l: receso[l][1] for l in receso}, orbita=orbita, craneo=craneo, pared=pared, nas=nas, L=L9, mid=mid, ye=ye, yf=yf, cab=cab), avisos)
    for k in nuevas:                                                           # las celdas que entran al frontal dejan de contarse como seno frontal
        if k.startswith('celda') and 'frontal_' + k[-3:] in E: E['frontal_' + k[-3:]] = E['frontal_' + k[-3:]] & ~nuevas[k]
    E.update(nuevas); fino = nd.gaussian_filter(v, .4); info['via'] = {}
    for l in receso:                                                           # calibre del trayecto y celdas que lo rodean
        k = LADO[l]; q = nd.gaussian_filter1d(ruta[l][receso[l][2]:].astype(float), 2, axis=0, mode='nearest'); mas = {}
        for c in nuevas:
            if c.startswith('celda') and c.endswith(k) and nuevas[c].any(): y = ifac.NOMBRES[c.split('_')[1]]; mas[y] = mas.get(y, False) | nuevas[c]
        r = via.leer(fino, q, esp, mas, l, craneo['R'] if craneo else np.eye(3))
        if 'i' in r: j = r.pop('i'); t = q[min(j + 2, len(q) - 1)] - q[max(j - 2, 0)]; r['punto'], r['eje'] = q[j], t / max(np.linalg.norm(t), 1e-6)
        for x in r['sin_aire']: x['punto'] = q[x.pop('i')]
        info['via'][k] = r
    # ---------- Bloque para la cirugía virtual del visor: densidad alrededor del receso; 255 = no se puede abrir ni atravesar ----------
    info['cirugia'] = {}; cuidar = nd.binary_dilation(orbita | (medidas.al_volumen(craneo, craneo['w'] == 1, v.shape) if craneo else False), iterations=int(round(mm))) & (fino > -450)
    for l in receso:
        k = LADO[l]; p = ruta[l]; j = receso[l][2]; q = [p[j:]] + [np.argwhere(M)[::7] for c, M in nuevas.items() if c.endswith(k) and c.startswith(('celda', 'etmoides_ant')) and M.any()]; q = np.concatenate(q + [p]); m = int(4 * mm)
        a, b = np.maximum(q.min(0) - m, 0), np.minimum(q.max(0) + m + 1, v.shape); s = tuple(slice(*t) for t in zip(a, b)); B = np.clip((fino[s] + 1000) / 6, 0, 254).round().astype(np.uint8); B[veda[l][s] | cuidar[s]] = 255
        info['cirugia'][k] = dict(bloque=B, desde=a, inicio=p[0] - a, salida=p[j] - a, fin=p[-1] - a)

    # ---------- Vasos ----------
    g = nd.gaussian_filter(v, .7); lejos = nd.distance_transform_edt(g > -250) * esp
    lib = np.argwhere((g > 0) & (g < 120) & (lejos > 2.8))
    def pegar(p, l): q = lib[(lib[:, 0] - mid) * l >= (p[0] - mid) * l - 1]; return q[np.argmin(((q - p) ** 2).sum(1))].astype(float)
    def guiado(P, hueso, R, r=0):
        P = [np.clip(np.round(p), 0, np.array(v.shape) - 1).astype(int) for p in P]; a = np.maximum(np.min(P, 0) - int(12 * mm), 0); b = np.max(P, 0) + int(12 * mm); s = tuple(slice(*t) for t in zip(a, b)); h = g[s]
        T = np.ones(h.shape, bool)
        for u, z in zip(P[:-1], P[1:]):
            for t in np.linspace(0, 1, 90): T[tuple(np.round(u + (z - u) * t).astype(int) - a)] = 0
        C = (1 + 12 * np.clip((h - hueso) / 150, 0, 3) + np.where(h < -200, 50, 0) + 20 * np.clip(r - lejos[s], 0, r)) * (1 + (nd.distance_transform_edt(T) * esp / R) ** 2); o = []
        for u, z in zip(P[:-1], P[1:]): m = MCP_Geometric(C); m.find_costs([tuple(u - a)], [tuple(z - a)]); o += m.traceback(tuple(z - a))
        return suavizar(np.array(o) + a, 3)
    for l in (-1, 1):
        k = LADO[l]; q = np.argwhere(vas == (10 if l < 0 else 9)); o = np.argwhere(E['optico_' + k])
        if len(q) * esp ** 3 > 60 and len(o):
            alto = q[q[:, 2] >= q[:, 2].max() - 2].mean(0); h = (o[:, 0] - mid) * l; fin = o[h <= np.percentile(h, 3)].mean(0)
            lac = np.array([mid + l * 10.2 * mm, alto[1] + 11 * mm, alto[2] + 7.8 * mm]); sup = fin + np.array([0, -3.6, -2.4]) * mm
            cvn = pegar(np.array([mid + l * 10.2 * mm, sup[1] - 3.6 * mm, (sup[2] + lac[2]) / 2]), l)
            lineas['carotida_est_' + k] = guiado([alto, alto + np.array([0, 1.2, 4.2]) * mm, pegar(lac, l), cvn, pegar(sup, l)], 110, 2.5, 3); E['carotida_' + k] = vas == (10 if l < 0 else 9)
        else: avisos.append(f'Carótida {TEXTO[l]}: no reconocida.')
        m = np.argwhere((sen == 1) & ((X - mid) * l > 0)); x = np.argwhere(E['maxilar_' + k])
        if len(m) and len(x):
            c0 = m[(m[:, 2] >= m[:, 2].max() - 14 * mm) & (m[:, 2] <= m[:, 2].max() - 6 * mm)]; c0 = c0[c0[:, 1] <= np.percentile(c0[:, 1], 25)].mean(0)
            t = x[:, 2].max(); b = x[(x[:, 2] > t - 15.6 * mm) & (x[:, 2] < t - 9.6 * mm)]
            if len(b):
                ppf = b[b[:, 1] <= np.percentile(b[:, 1], 2)].mean(0) + np.array([-l * 1.8, -3.6, 0]) * mm; ini = c0 + np.array([-l * 5.4, -1.2, 0]) * mm
                lineas['maxint_est_' + k] = guiado([ini, (ini + ppf) / 2 + np.array([l * 4, 0, -2.4]) * mm, ppf, ppf + np.array([-l * 4.8, 1.8, 1.8]) * mm], 130, 4)
        else: avisos.append(f'Maxilar interna {TEXTO[l]}: faltan referencias óseas para estimarla.')
    # senos cuyo contorno da la red: cuánto está velado
    for c, t in (('maxilar', 'Seno maxilar'), ('frontal', 'Seno frontal')):
        for l in (-1, 1):
            M = E.get(f'{c}_{LADO[l]}')
            if M is None or M.sum() * esp ** 3 < 300: continue
            I = nd.binary_erosion(M, iterations=2); f = float((L[I if I.any() else M] > -500).mean())
            if f > .85: E[f'{c}_vel_{LADO[l]}'] = E.pop(f'{c}_{LADO[l]}')
            elif f > .1: avisos.append(f'{t} {TEXTO[l]}: velado en parte ({100 * f:.0f} %).')
    m, li, info['medidas'] = medidas.medir(v, esp, S, E, craneo, pared, orbita, mid, grueso); E.update(m); lineas.update(li)
    return E, lineas, avisos, info

# ---------- Salida ----------
GRUPOS = [('ojo', 'Ojo', 'Ojos', 'e8eef2', 'buena'), ('optico', 'Nervio óptico', 'Nervio óptico', 'f7e463', 'buena'),
          ('carotida', 'Carótida interna', 'Carótida interna', 'e23b3b', 'buena'), ('carotida_est', 'Carótida interna', 'Carótida interna', 'ff8a7a', 'estimada'),
          ('maxint_est', 'Arteria maxilar interna', 'Maxilar interna', 'ff5fa2', 'estimada'), ('maxilar', 'Seno maxilar', 'Senos maxilares', '4f9fe0', 'buena'),
          ('esfenoides', 'Seno esfenoidal', 'Esfenoides', 'a07be8', 'media'), ('frontal', 'Seno frontal', 'Seno frontal', '35c5d6', 'media'), ('drenaje', 'Drenaje frontal', 'Drenaje frontal', 'ffffff', 'media'),
          ('dehiscencia', 'Posible dehiscencia del canal etmoidal', 'Posible dehiscencia', 'ff2020', 'media'), ('etmant', 'Arteria etmoidal anterior', 'Etmoidal anterior', 'ff4b4b', 'media'), ('etmant_est', 'Arteria etmoidal anterior', 'Etmoidal anterior', 'ff9d8a', 'estimada'),
          ('etmpost', 'Arteria etmoidal posterior', 'Etmoidal posterior', 'd8453f', 'media'), ('lamela', 'Lamela lateral', 'Lamela lateral', 'ffc21a', 'media'), ('basal', 'Lamela basal', 'Lamela basal', 'f4f0e6', 'media'),
          # receso frontal: anteriores en naranjas, posteriores en verdes, mediales en rosa
          ('celda_agger', 'Agger nasi', 'Agger nasi', 'ff7a1a', 'media'), ('celda_supraagger', 'Supra agger', 'Supra agger', 'ffb347', 'media'), ('celda_supraaggerfrontal', 'Supra agger frontal', 'Supra agger frontal', 'ffe08a', 'media'),
          ('celda_bulla', 'Bulla etmoidal', 'Bulla etmoidal', '2fb457', 'media'), ('celda_suprabulla', 'Supra bulla', 'Supra bulla', 'a6dc3c', 'media'), ('celda_suprabullafrontal', 'Supra bulla frontal', 'Supra bulla frontal', '7ff0c0', 'media'),
          ('celda_supraorbitaria', 'Celda supraorbitaria', 'Supraorbitaria', 'c98a5a', 'media'), ('celda_septal', 'Celda septal frontal', 'Septal frontal', 'ff6ee0', 'media'),
          ('etmoides_ant', 'Otras celdas etmoidales anteriores', 'Otras etmoidales anteriores', '6fa98a', 'media'), ('etmoides_post', 'Etmoides posterior', 'Etmoides posterior', '4a6fd0', 'media')]
# variante velada de cada seno o celda: mismo grupo, tono más oscuro
GRUPOS = [x for c, n, g, k, f in GRUPOS for x in [(c, n, g, k, f)] + ([(c + '_vel', n + ' (velado)', g, ''.join(f'{int(int(k[i:i + 2], 16) * .5):02x}' for i in (0, 2, 4)), 'media')] if c in ('maxilar', 'esfenoides', 'frontal') or c.startswith(('celda', 'etmoides')) else [])]
RADIO = {'carotida_est': 2.4, 'maxint_est': 1.3, 'etmant': .8, 'etmant_est': .8, 'etmpost': .8}

def guardar(forma, esp, a_lps, E, lineas, avisos, info):
    lps = lambda p: (np.c_[p, np.ones(len(p))] @ a_lps.T)[:, :3]
    G = np.zeros(forma, np.uint8); estr, blob = [], bytearray()
    def meter(a): i = len(blob); b = a.tobytes(); blob.extend(b); blob.extend(b'\0' * (-len(b) % 4)); return [i, int(a.size)]
    for clave, nom, grupo, color, conf in GRUPOS:
        for k in ('izq', 'der'):
            c = f'{clave}_{k}'; M = E.get(c); T = lineas.get(c); it = None
            if clave in RADIO and T is not None:                                   # línea estimada: tubo
                M = np.ones(forma, bool); M[tuple(np.clip(np.round(T), 0, np.array(forma) - 1).astype(int).T)] = 0; M = nd.distance_transform_edt(M) * esp < RADIO[clave]
            if M is None or not np.any(M): continue
            if len(estr) >= 62: break                                          # tope de la paleta del visor
            i = len(estr) + 1; G[M & (G == 0)] = i; o = nd.find_objects(M.astype(int))[0]; o = tuple(slice(max(0, s.start - 3), s.stop + 3) for s in o)
            f = nd.gaussian_filter(np.pad(M[o].astype(np.float32), 1), .8); volu = M.sum() * esp ** 3
            V, C, _, _ = marching_cubes(f, .45, step_size=2 if volu > 4000 else 1); V = lps(V - 1 + [s.start for s in o]); lo, hi = V.min(0), V.max(0)
            it = dict(id=i, clave=c, nombre=nom + (', lado ' if clave.startswith(('celda', 'etmoides', 'basal', 'lamela')) else ' ') + ('izquierdo' if k == 'izq' else 'derecho'), grupo=grupo, color=color, confianza=conf, volumen_ml=round(float(volu / 1000), 2), lo=lo.tolist(), hi=hi.tolist(),
                      v=meter(np.round((V - lo) / np.maximum(hi - lo, 1e-6) * 65535).astype('<u2')), c=meter(C.astype('<u4')))
            estr.append(it)
    vs = [f"{e['nombre'].replace(' (velado)', '').lower()} ({str(e['volumen_ml']).replace('.', ',')} ml)" for e in estr if '_vel_' in e['clave']]
    if vs: avisos = ['Sin aire, segmentado por sus paredes óseas (tono más oscuro): ' + ', '.join(vs) + '.'] + avisos
    rec = {}
    for k in ('izq', 'der'):
        d = info.get('drenaje_' + k)
        r = info.get('via', {}).get(k)
        if d and r:
            for x in [r] + r['sin_aire']:
                if 'punto' in x: x['punto'] = lps(np.array([x['punto']], float))[0].round(2).tolist()
            if 'eje' in r: x = a_lps[:3, :3] @ r['eje']; r['eje'] = (x / np.linalg.norm(x)).round(4).tolist()
            d['via'] = r
        if d: d['estrecho_lps'] = lps(np.array([d.pop('estrecho')], float))[0].round(2).tolist(); rec[k] = dict(puntos=lps(lineas['drenaje_' + k]).round(2).tolist(), **d)
    o = nd.find_objects((G > 0).astype(int))[0]; g = G[o]; M = a_lps.copy(); M[:3, 3] = lps(np.array([[s.start for s in o]], float))[0]
    med = info.get('medidas') or {}; pto = lambda p: lps(np.array([p], float))[0].round(2).tolist()
    def a_lps_todo(o):
        if isinstance(o, dict): return {k: a_lps_todo(x) for k, x in o.items()}
        return [a_lps_todo(x) for x in o] if isinstance(o, list) else pto(o) if isinstance(o, np.ndarray) else o
    for x in ('normal', 'lateral'):
        if x in med: n = a_lps[:3, :3] @ np.array(med[x]); med[x] = (n / np.linalg.norm(n)).round(4).tolist()
    cir = {}
    for k, c in info.get('cirugia', {}).items():
        M2 = a_lps.copy(); M2[:3, 3] = lps(np.array([c['desde']], float))[0]
        cir[k] = dict(dims=list(c['bloque'].shape), matriz=M2[:3].ravel().tolist(), desde=[int(x - s.start) for x, s in zip(c['desde'], o)], datos=meter(np.asfortranarray(c['bloque']).ravel('F')), **{x: [int(y) for y in c[x]] for x in ('inicio', 'salida', 'fin')})
    cab = dict(version=1, esp=float(esp), cirugia=cir, medidas=a_lps_todo(med), estructuras=estr, drenaje=rec, celdas=info.get('celdas_receso', []), lamela_basal=info.get('lamela_basal', {}), avisos=avisos,
               etiquetas=dict(dims=list(g.shape), matriz=M[:3].ravel().tolist(), datos=meter(np.asfortranarray(g).ravel('F'))))
    j = json.dumps(cab, ensure_ascii=False).encode(); j += b' ' * (-(8 + len(j)) % 4)
    return gzip.compress(b'VSEG' + struct.pack('<I', len(j)) + j + bytes(blob), 6, mtime=0), cab

async def segmentar(v, esp, M, correr, avance=lambda *a: None, parche=PARCHE, grueso=1.):
    """v, M: salida de remuestrear. Devuelve el archivo .vrseg y su cabecera."""
    lo, hi, S = await redes(v, esp, correr, avance, parche); avance('calculo', 0, 1); T = np.eye(4); T[:3, 3] = lo
    c = v[tuple(slice(*s) for s in zip(lo, hi))].astype(np.float32); return guardar(c.shape, esp, M @ T, *analizar(c, esp, S, grueso))
