"""Medidas prequirúrgicas sobre la TC de senos: Keros, arterias etmoidales y Lund-Mackay. Las usa nucleo.py.
Índices en la grilla derecha de nucleo.remuestrear: x hacia la derecha del paciente, y adelante, z arriba. Todo es estimación automática sin validar."""
import numpy as np, scipy.ndimage as nd
from skimage.segmentation import watershed

LADO = {-1: 'izq', 1: 'der'}; TEXTO = {-1: 'izquierdo', 1: 'derecho'}
TIPO = {1: 'I', 2: 'II', 3: 'III'}
RIESGO = {1: 'bajo', 2: 'intermedio', 3: 'alto'}

PASOS = [(a, b) for a in (-2, -1, 0, 1, 2) for b in (-1, 0, 1)]

def cruzar(C, fin, l):
    """Costo mínimo de ir de cada vóxel a `fin` avanzando siempre hacia la línea media: la arteria cruza, nunca corre solo de atrás a adelante."""
    n = C.shape[0]; T = np.full(C.shape, 1e9); V = np.full(C.shape, -1, np.int8); orden = range(n) if l > 0 else range(n - 1, -1, -1); ant = None
    for x in orden:
        if ant is not None:
            for i, (a, b) in enumerate(PASOS):
                q = np.pad(T[ant], ((2, 2), (1, 1)), constant_values=1e9)[2 + a:, 1 + b:][:C.shape[1], :C.shape[2]] + (C[x] + C[ant]) / 2 * (1 + a * a + b * b) ** .5; m = q < T[x]; T[x][m] = q[m]; V[x][m] = i
        m = fin[x]; T[x][m] = 0; V[x][m] = -1; ant = x
    return T, V

def seguir(V, p, l):
    r = [tuple(p)]
    while V[r[-1]] >= 0: a, b = PASOS[V[r[-1]]]; x, y, d = r[-1]; r.append((x - l, y + a, d + b))
    return np.array(r)

def ejes(cav, orb, esp):
    """Endereza la cabeza girada o inclinada: eje izquierda-derecha por las dos órbitas y punto medio por la parte alta del tabique."""
    X = np.arange(cav.shape[0])[:, None, None]; i = np.where(cav == 15, X, -1).max(0); d = np.where(cav == 14, X, 9999).min(0); ok = (i > 0) & (d < 9999) & (d > i) & ((d - i) * esp < 13)
    if ok.sum() * esp ** 2 < 200: return None
    P = np.argwhere(ok); zt = np.percentile(P[:, 1], 99.5); q = P[:, 1] > zt - 15 / esp; cen = np.array([np.median(((i + d) / 2)[ok][q]), np.median(P[q, 0]), zt])
    o = np.argwhere(orb > 0); o = [o[(o[:, 0] - cen[0]) * l > 0] for l in (-1, 1)]
    if min(map(len, o)) * esp ** 3 < 2000: return None
    ex = o[1].mean(0) - o[0].mean(0); ex /= np.linalg.norm(ex)
    if ex[0] < .85: return None
    ey = np.array([0, 1, 0]) - ex[1] * ex; ey /= np.linalg.norm(ey); return cen, np.stack([ex, ey, np.cross(ex, ey)], 1)

def base_craneo(v, esp, S, cresta):
    """Endereza la zona del techo etmoidal y la reparte entre cerebro (1), nariz y celdas (2) y órbita (3). El límite sigue la lámina ósea aunque sea muy fina."""
    mm = 1 / esp; orb, cav = S['orbita'], S['cavidades']; p = np.argwhere(np.isin(cav, (14, 15))); ej = ejes(cav, orb, esp)
    if ej is None or not np.isin(orb, (10, 19)).any(): return None
    cen, R = ej; yo = min(np.argwhere(orb == k)[:, 1].min() for k in (10, 19) if (orb == k).any())
    n0 = np.array([27 * mm, cen[1] - yo + 5 * mm, 20 * mm]).astype(int); n1 = np.array([27 * mm, p[:, 1].max() - cen[1] + 3 * mm, 34 * mm]).astype(int)
    a_orig = lambda q: cen + (np.asarray(q, float) - n0) @ R.T                  # del bloque enderezado a los índices de v
    girar = lambda M, o, cv: nd.affine_transform(M, R, cen - R @ n0, output_shape=tuple(n0 + n1 + 1), order=o, mode='constant', cval=cv)
    u = girar(v, 1, -1000.); orb = girar(orb, 0, 0); na = np.isin(girar(cav, 0, 0), (14, 15)); o = orb > 0
    g1 = nd.gaussian_filter(u, .45 * mm); D = nd.distance_transform_edt(np.pad((g1 > -20) & (g1 < 125), 1, mode='edge'))[1:-1, 1:-1, 1:-1] * esp
    lab, n = nd.label(D > 2.2); c = np.bincount(lab[:, :, int(-8 * mm):].ravel(), minlength=n + 1); c[0] = 0
    if not c.any(): return None
    nuc = lab == c.argmax(); lab, n = nd.label((D > 1.05) & (nd.distance_transform_edt(~na) * esp > 1.3) & ~o); cer = np.isin(lab, np.setdiff1d(np.unique(lab[nuc]), [0]))
    aire = nd.binary_opening((u < -350) | na) | (u < -600); pared = np.maximum(nd.gaussian_filter(u, .5), -150) + 2 * cresta(np.maximum(u, -150), .48 * mm)
    m = np.zeros(u.shape, int); m[nd.binary_erosion(o)] = 3; m[aire] = 2; m[cer] = 1; w = watershed(pared, m)
    H = np.where((w == 1).any(2), (w == 1).argmax(2), np.nan).astype(float)     # altura del piso intracraneal en cada columna
    return dict(a_orig=a_orig, R=R, cen=cen, n0=n0, giro=float(np.degrees(np.arccos(min(1, R[0, 0])))), u=u, w=w, H=H, mid=float(n0[0]), nas=na, conducto={l: conducto_optico(u, orb == k, esp) for l, k in ((-1, 10), (1, 19)) if (orb == k).sum() * esp ** 3 > 60})

def al_volumen(b, M, forma):
    """Máscara del bloque enderezado, llevada a la grilla de v."""
    R = b['R'].T; return nd.affine_transform(M.astype(np.uint8), R, b['n0'] - R @ b['cen'], output_shape=forma, order=0) > 0

def conducto_optico(v, N, esp):
    """Corte coronal donde el nervio óptico sale del conducto a la órbita: deja de estar rodeado de hueso."""
    ys = np.flatnonzero(N.any((0, 2))); X, Z = np.indices((N.shape[0], N.shape[2])); hueso = []
    for y in ys:
        P = np.argwhere(N[:, y]).mean(0); d = np.hypot(X - P[0], Z - P[1]) * esp; hueso.append((v[:, y][(d > 2.5) & (d < 6)] > 250).mean())
    h = nd.gaussian_filter1d(np.array(hueso), 1 / esp, mode='nearest'); q = np.flatnonzero(h > .18); return int(ys[q[-1]] + 1 if len(q) else ys[0])

def keros(b, esp):
    """Profundidad de la fosa olfatoria, corte coronal por corte: del piso de la fosa al hombro donde la lamela lateral se une al techo etmoidal."""
    mm = 1 / esp; m = b['mid']; H = b['H']; H = np.where(np.isnan(H), np.nan, nd.median_filter(np.nan_to_num(H, nan=-1), (3, int(2 * mm) | 1))); out = {}; ny = H.shape[1]
    for l in (-1, 1):
        x = np.round(m + l * np.arange(int(11.5 * mm))).astype(int); T = np.full((ny, 5), np.nan); T[:, 0] = np.nan; toca = np.zeros(ny, bool)
        for y in range(ny):
            h = H[x, y]
            if np.isnan(h).any(): continue
            j = int(1 * mm); g = h[j:int(6.5 * mm)]; k = j + int(np.argmax(g <= g.min() + .5 * mm)); q = h[k:]; r = np.arange(len(q)); i = int(np.argmax(q - q[0] - (q[-1] - q[0]) * r / max(1, r[-1])))
            T[y] = (q[i] - q[0]) * esp, x[k], q[0], x[k + i], q[i]
            z = int(q[0]); lo, hi = sorted((int(m), int(m + l * 5 * mm))); toca[y] = b['nas'][lo:hi + 1, y, max(0, z - int(9 * mm)):z + 1].any()   # la fosa nasal queda justo debajo
        ok = toca & np.isfinite(T[:, 0]) & (np.arange(ny) >= min(b['conducto'].values(), default=0))   # la fosa olfatoria está por delante del conducto óptico
        if ok.any(): ok &= T[:, 2] <= np.percentile(T[ok, 2], 10) + 5.5 * mm
        lab, n = nd.label(nd.binary_closing(ok, iterations=2) & np.isfinite(T[:, 0]))
        if not n: continue
        c = 1 + int(np.argmax(np.bincount(lab)[1:])); ys = np.flatnonzero(lab == c)
        if len(ys) * esp < 8: continue
        d = nd.median_filter(T[ys, 0], max(3, int(round(3 * mm)) | 1), mode='nearest'); y = ys[int(np.argmax(d))]; p = float(d.max())
        tr = ys[np.abs(ys - y) <= 1.5 * mm]; y = int(tr[np.argmin(np.abs(T[tr, 0] - p))]); n = 1 if p < 3.5 else 2 if p < 7.5 else 3
        r = int(round(1.2 * mm)); q = [b['u'][max(0, x - r):x + r + 1, max(0, j - r):j + r + 1, max(0, int(H[x, j]) - r):int(H[x, j]) + r + 1].max() for j in tr for x in range(int(min(T[j, [1, 3]])), int(max(T[j, [1, 3]])) + 1) if np.isfinite(H[x, j])]
        out[l] = dict(sirve=bool(len(q) and np.mean(np.array(q) > 200) >= .4), prof=p, tipo=n, y=y, piso=T[y, [1, 2]], techo=T[y, [3, 4]], ys=ys, T=T, d=d)
    return out

def arterias(b, K, esp):
    """Arterias etmoidales: barras finas que cruzan el techo etmoidal desde la órbita hasta la lamela lateral, buscadas cerca de donde suelen estar.
    Trabaja en un techo 'aplanado': la tercera coordenada es la profundidad bajo el piso intracraneal."""
    mm = 1 / esp; u, w, m = b['u'], b['w'], b['mid']; H = b['H']; nd_ = int(8 * mm); out = {}
    h = nd.median_filter(np.where(np.isnan(H), -1, H), 3); X, Y = np.indices(H.shape); W = np.full(H.shape + (nd_,), 300, np.float32); Q = np.zeros(H.shape + (nd_,), np.int8)
    for d in range(nd_):
        z = h - d; ok = (h >= 0) & (z >= 0); W[ok, d] = u[X[ok], Y[ok], z[ok].astype(int)]; Q[ok, d] = w[X[ok], Y[ok], z[ok].astype(int)]
    G = nd.gaussian_filter1d(np.clip(W, -700, 250), .4 * mm, axis=2); s = .75 * mm
    xx, yy, xy = (nd.gaussian_filter(G, (s, s, 0), order=o) * s * s for o in ((2, 0, 0), (0, 2, 0), (1, 1, 0)))
    r = np.maximum(0, -((xx + yy) / 2 - np.sqrt(((xx - yy) / 2) ** 2 + xy ** 2))); ang = .5 * np.arctan2(2 * xy, xx - yy)   # dirección perpendicular a la barra
    r *= np.sin(ang) ** 2                                              # las barras que van de adelante atrás no son la arteria
    k = int(3 * mm); hondo = np.concatenate([r[:, :, k:], np.repeat(r[:, :, -1:], k, 2)], 2); r = np.maximum(0, r - .4 * hondo)   # un tabique sigue hacia abajo; un canal, no
    for l in (-1, 1):
        if l not in K: continue
        lat = np.abs(X - m) * ((X - m) * l > 0) * esp; T = K[l]['T']; hom = np.where(np.isfinite(T[:, 3]), T[:, 3], np.nan); f = np.isfinite(hom)
        if f.sum() < 5: continue
        hom, fon = (nd.median_filter(np.interp(np.arange(len(T)), np.flatnonzero(f), T[f, i]), int(4 * mm) | 1) for i in (3, 1))
        zona = (Q == 2) & (((X - fon[Y]) * l > 0) & (lat < 24))[:, :, None]; D = np.arange(nd_) * esp; orbita = nd.binary_dilation(Q == 3, iterations=2)
        ini = zona & orbita & (D > .4) & (D < 7); fin = zona & (((X - fon[Y]) * l <= np.maximum(1, .6 * (hom - fon)[Y] * l)))[:, :, None] & (D < 3)
        y0 = b['conducto'].get(l)
        if y0 is None or not ini.any() or not fin.any(): continue
        C = np.where(zona, 1 / (.02 + np.minimum(r / 150, 1)), 1e4) + 3 * (D > 5.5); C = C.astype(float); C[np.broadcast_to(nd.distance_transform_edt(Q != 3) * esp < 1.5, C.shape)] *= 2.5; C[~zona] = 1e4   # correr pegado a la lámina papirácea cuesta más
        I = np.argwhere(ini); largo = np.maximum(4, np.abs(I[:, 0] - fon[I[:, 1]]) * esp); yy_ = (I[:, 1] - y0) * esp
        out[l] = dict(y0=int(y0)); usado = None
        for nombre, mu, sg in (('ant', 16, 3), ('post', 5.4, 2)):
            yb = np.arange(C.shape[1]); C2 = C.copy(); C2[:, (yb < y0 + (mu - 2.5 * sg) * mm) | (yb > y0 + (mu + 2.5 * sg + 6 * (nombre == 'ant')) * mm)] = 1e4
            cost, V = cruzar(C2, fin, l); c = cost[ini] * esp / largo
            p = c / 3 + .5 * ((yy_ - mu) / sg) ** 2 + 1e3 * (c > 1e3)
            if usado is not None: q = usado - yy_; p = p + 1e3 * ((q < 5) | (q > 18))
            j = int(np.argmin(p))
            if p[j] > 60: continue
            q = seguir(V, I[j], l); t = tuple(q.T); usado = yy_[j] if nombre == 'ant' else usado; cerca = np.ones(C.shape[:2], bool); cerca[t[:2]] = 0; C[nd.distance_transform_edt(cerca) * esp < 3] = 1e4   # la posterior no puede usar el mismo canal
            otros = np.abs(yy_ - yy_[j]) > 4; riv = float((p[otros] - p[j]).min()) if otros.any() else 9
            P = np.c_[q[:, 0], q[:, 1], h[q[:, 0], q[:, 1]] - q[:, 2]].astype(float)
            out[l][nombre] = dict(p=P, prof=q[:, 2] * esp, contraste=float(np.median(r[t])), debil=float(np.percentile(r[t], 20)), costo=float(c[j]), puntaje=float(p[j]), rival=riv, y=float(yy_[j]))
    return out

def dehiscencia(b, P, esp):
    """Tramos del canal donde, hacia el lado de las celdas aireadas, no se ve pared ósea entre la arteria y el aire. P: puntos en el bloque enderezado."""
    u = nd.gaussian_filter(b['u'], .4); P = nd.gaussian_filter1d(P, 1.2 / esp, axis=0, mode='nearest'); t = np.gradient(P, axis=0); t /= np.maximum(np.linalg.norm(t, axis=1, keepdims=True), 1e-6)
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))] * esp; R = np.arange(0, 3.2, .5 * esp) / esp; mal = np.zeros(len(P), bool)
    for i, p in enumerate(P):
        if s[i] < 1.5 or s[-1] - s[i] < 1.5: continue                          # los extremos están dentro del hueso de la órbita y de la lamela
        n1 = np.cross(t[i], [0, 0, 1.]); n1 /= max(np.linalg.norm(n1), 1e-6); n2 = np.cross(n1, t[i]); n2 *= np.sign(n2[2]) or 1
        D = np.array([np.cos(a) * n1 - np.sin(a) * n2 for a in np.radians(np.arange(0, 181, 20))]); h = nd.map_coordinates(u, (p + D[:, None] * R[None, :, None]).transpose(2, 0, 1), order=1, mode='nearest')
        aire = h < -450; k = np.where(aire.any(1), aire.argmax(1), 0); sirve = k > 0
        if sirve.sum() < 3: continue
        pared = np.array([h[j, :k[j]].max() for j in np.flatnonzero(sirve)]); mal[i] = (pared < 110).mean() > .4
    lab, n = nd.label(nd.binary_closing(mal, iterations=1)); r = []
    for i in range(1, n + 1):
        q = np.flatnonzero(lab == i)
        if s[q[-1]] - s[q[0]] >= 1.4: r.append((q[0], q[-1], float(s[q[-1]] - s[q[0]])))
    return r, s, P

def ocupado(M, v, esp, erosion=1):
    I = nd.binary_erosion(M, iterations=erosion); I = I if I.sum() > 50 else M; return float((nd.gaussian_filter(v, .4)[I] > -500).mean())

def lund_mackay(v, esp, S, E, corte, mid, pared, orbita):
    """Lund-Mackay: 0, 1 o 2 por seno y 0 o 2 por complejo osteomeatal. El límite entre etmoides anterior y posterior es la lamela basal; corte[l] es la posición habitual, si no se la reconoció."""
    mm = 1 / esp; L = nd.gaussian_filter(v, .4); nas = np.isin(S['cavidades'], (14, 15)); Y = np.arange(v.shape[1])[None, :, None]; X = np.arange(v.shape[0])[:, None, None]; Z = np.arange(v.shape[2]); out = {}
    junta = lambda pre, k: np.any([E[c] for c in E if c.endswith('_' + k) and c.startswith(pre)] or [np.zeros(v.shape, bool)], 0)
    def compartimiento(M):                                                    # aire + partes blandas gruesas dentro del contorno; los tabiques finos no cuentan
        if M.sum() * esp ** 3 < 250: return None
        o = nd.find_objects(M.astype(int))[0]; o = tuple(slice(max(0, s.start - int(4 * mm)), s.stop + int(4 * mm)) for s in o); m = M[o]; r = int(round(2.4 * mm))
        c = nd.distance_transform_edt(nd.distance_transform_edt(~m) <= r) > r; l = L[o]; aire = c & (l < -500)
        b = c & (l > -300) & (l < 130) & ~pared[o] & ~nas[o] & ~orbita[o] & (S['senos'][o] != 5); b = nd.binary_dilation(nd.distance_transform_edt(b) * esp > 1, iterations=2) & b
        a, b = aire.sum() * esp ** 3, b.sum() * esp ** 3
        return None if a < 60 and b < 600 else float(b / (a + b))              # un resto chico sin aire no alcanza para decir que es el seno
    nota = lambda f: 0 if f < .1 else 2 if f > .93 else 1
    for l in (-1, 1):
        k = LADO[l]; r = {}; mx = junta('maxilar', k); fr = junta('frontal', k); et = junta('etmoides', k) | junta('celda', k) | (junta('drenaje', k) & (S['senos'] != 6)); es = junta('esfenoides', k); po = junta('etmoides_post', k)
        for nombre, f in (('maxilar', ocupado(mx, v, esp) if mx.sum() * esp ** 3 > 300 else None), ('etmoides_ant', compartimiento(et & ~po if po.any() else et & (Y >= corte[l]))), ('etmoides_post', compartimiento(po if po.any() else et & (Y < corte[l]))),
                          ('esfenoides', compartimiento(es)), ('frontal', ocupado(fr, v, esp) if fr.sum() * esp ** 3 > 150 else None)):
            r[nombre] = dict(ocupacion=None if f is None else round(f, 2), puntos=0 if f is None else nota(f))
        com = None; fm = r['maxilar']['ocupacion']
        if fm is not None and fm > .93: com = 999                             # maxilar sin aire: se da por bloqueado
        elif fm is not None:                                          # ¿hay aire continuo del maxilar al meato medio?
            z = np.argwhere(mx)[:, 2]; alto = (Z > np.percentile(z, 60)); o = nd.find_objects(mx.astype(int))[0]; o = tuple(slice(max(0, s.start - int(q * mm)), s.stop + int(q * mm)) for s, q in zip(o, (22, 4, 8)))
            ini = nd.binary_erosion(mx[o]) & alto[None, None, o[2]]; fin = nas[o] & alto[None, None, o[2]] & (np.abs(X[o[0]] - mid) * esp > 4); com = 999
            for u in (-700, -600, -500, -400, -300, -200):
                a = (L[o] < u) & (alto[None, None, o[2]]); q, _ = nd.label(a)
                if np.setdiff1d(np.intersect1d(q[ini], q[fin]), [0]).size: com = u; break
        r['com'] = dict(ocupacion=com, puntos=0 if com is None or com <= -300 else 2); r['total'] = sum(x['puntos'] for x in r.values()); out[k] = r
    out['total'] = out['izq']['total'] + out['der']['total']; return out

SENOS = [('maxilar', 'Maxilar'), ('etmoides_ant', 'Etmoides anterior'), ('etmoides_post', 'Etmoides posterior'), ('esfenoides', 'Esfenoides'), ('frontal', 'Frontal'), ('com', 'Complejo osteomeatal')]

def medir(v, esp, S, E, b, pared, orbita, mid, grueso):
    """Junta todo. Devuelve lo que se dibuja (máscaras y líneas, en índices de v) y las medidas para mostrar. `grueso`: separación original de los cortes en mm."""
    mm = 1 / esp; masc, lineas = {}, {}; med = dict(grueso=round(float(grueso), 2), keros={}, arterias={}, avisos=[])
    if b is None: med['avisos'].append('No se pudo ubicar la base del cráneo: no hay Keros ni arterias etmoidales. ¿La TC incluye las órbitas y el techo del etmoides?'); K, A = {}, {}
    else:
        K = keros(b, esp); K = {l: r for l, r in K.items() if r['sirve']}; A = arterias(b, K, esp); f = lambda q: b['a_orig'](q)
        for l in (-1, 1):
            if l not in K: med['avisos'].append(f"No pude medir Keros del lado {TEXTO[l]}: el hueso del techo no se distingue bien (senos muy ocupados con cortes gruesos, o zona no incluida). Medilo a mano en el coronal.")
        med['lateral'] = b['R'][:, 0].tolist(); med['normal'] = b['R'][:, 1].tolist()                                  # hacia adelante, en ejes de v
    for l, r in K.items():
        k = LADO[l]; y = r['y']; p = r['prof']
        med['keros'][k] = dict(mm=round(p, 1), tipo=TIPO[r['tipo']], riesgo=RIESGO[r['tipo']], limite=bool(min(abs(p - 3.5), abs(p - 7.5)) <= max(.6, esp)), piso=f([r['piso'][0], y, r['piso'][1]]), techo=f([r['techo'][0], y, r['techo'][1]]))
        M = np.zeros(v.shape, bool); d = np.linspace(0, 1, int(24 * mm))
        for y in r['ys']:
            q = r['T'][y]
            if np.isfinite(q[0]) and q[0] > 1:                                 # la lamela en ese corte: el piso intracraneal entre el fondo de la fosa y el hombro
                x = np.round(q[1] + (q[3] - q[1]) * d).astype(int); h = b['H'][x, y]; z = [(x[i], y, w) for i in range(len(x) - 1) for w in np.arange(min(h[i], h[i + 1]), max(h[i], h[i + 1]) + 1)] if np.isfinite(h).all() else []
                if z: j = np.round(f(z)).astype(int); j = j[((j >= 0) & (j < v.shape)).all(1)]; M[tuple(j.T)] = 1
        masc['lamela_' + k] = nd.binary_dilation(M)
    if len(K) == 2: med['asimetria'] = round(abs(K[1]['prof'] - K[-1]['prof']), 1)
    for l in (-1, 1):
        if b is None or l not in b['conducto']: continue
        k = LADO[l]; med['arterias'][k] = {}
        for q, mu in (('ant', 16), ('post', 5.4)):
            a = A.get(l, {}).get(q); y0 = b['conducto'][l]; r = dict(estado='no')
            if a is not None and a['costo'] < 4.5 and a['contraste'] > 50:
                r['estado'] = 'visible' if a['costo'] < 3 and a['contraste'] > 85 and a['debil'] > 50 else 'probable'
            if q == 'post' and r['estado'] == 'probable': r['estado'] = 'no'   # en las pruebas, una posterior dudosa casi nunca fue real
            if r['estado'] == 'no':
                y = int(y0 + mu * mm); h = b['H'][int(b['mid'] + l * 9 * mm), min(y, b['H'].shape[1] - 1)]
                if np.isfinite(h): r['punto'] = f([b['mid'] + l * 9 * mm, y, h])
            else:
                D, s, P = dehiscencia(b, a['p'], esp); lineas[('etmant' if q == 'ant' else 'etmpost') + ('' if r['estado'] == 'visible' else '_est') + '_' + k] = f(P); n = np.round(P).astype(int); c = len(P) // 2
                sobre = [np.nanmin(np.r_[b['u'][x, y, z + 1:int(max(z + 1, b['H'][x, y]))], 999]) < -400 for x, y, z in n[len(n) // 5:-len(n) // 5 or None] if np.isfinite(b['H'][x, y])]
                r.update(punto=f(P[c]), prof=round(float(np.median(a['prof'])), 1), conducto=round(float((P[c][1] - y0) * esp), 1), largo=round(float(s[-1]), 1), colgante=bool(len(sobre) and np.mean(sobre) > .35))
                r['evaluable'] = bool(r['estado'] == 'visible' and grueso <= 1.05)
                r['dehiscencias'] = []
                for i, j, g in D if r['evaluable'] else []:
                    h = (i + j) // 2; M = np.zeros(v.shape, bool); m = np.round(f(P[i:j + 1])).astype(int); M[tuple(m.T)] = 1; e = f'dehiscencia_{k}'; masc[e] = masc.get(e, False) | nd.binary_dilation(M, iterations=max(1, int(round(1.4 * mm))))
                    r['dehiscencias'].append(dict(punto=f(P[h]), desde=round(float(s[i]), 1), hasta=round(float(s[j]), 1), a_lamela=round(float(s[-1] - s[h]), 1), prof=round(float(a['prof'][h]), 1), conducto=round(float((P[h][1] - y0) * esp), 1)))
            med['arterias'][k][q] = r
    et = np.argwhere(np.any([E[c] for c in E if c.startswith('etmoides')] or [np.zeros(v.shape, bool)], 0)); my = float(np.median(et[:, 1])) if len(et) else v.shape[1] / 2
    corte = {l: float(b['a_orig']([b['mid'], b['conducto'][l] + 10.5 * mm, b['n0'][2]])[1]) if b and l in b['conducto'] else my for l in (-1, 1)}
    med['lund'] = lund_mackay(v, esp, S, E, corte, mid, pared, orbita); return masc, lineas, med
