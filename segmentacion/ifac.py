"""Nombre anatómico de las celdas etmoidales y del receso frontal, y lamela basal del cornete medio. Lo usa nucleo.py.
Clasificación IFAC (Wormald et al., Int Forum Allergy Rhinol 2016;6:677-96, doi 10.1002/alr.21738). Son reglas de posición sobre celdas ya separadas: estimación sin validar."""
import numpy as np, scipy.ndimage as nd
from skimage.segmentation import watershed

VER = False                                                                    # imprime las medidas de cada celda, para ajustar las reglas
LADO = {-1: 'izq', 1: 'der'}; TEXTO = {-1: 'izquierdo', 1: 'derecho'}
NOMBRES = dict(agger='agger nasi', supraagger='supra agger', supraaggerfrontal='supra agger frontal', bulla='bulla etmoidal', suprabulla='supra bulla', suprabullafrontal='supra bulla frontal', supraorbitaria='supraorbitaria', septal='septal frontal')

def lamela_basal(P, C, vol, R, esp, y0):
    """Límite entre etmoides anterior y posterior: la lámina ósea que cruza todo el laberinto en sentido coronal sin partir celdas, cerca de 10 mm por delante del conducto óptico.
    P: puntos (mm, enderezados) de las celdas; C: celda de cada punto; R: (puntos de la zona, cuánto hueso laminar hay en cada uno). Devuelve la mejor lámina para cada distancia: puntaje, fracción de cada celda que queda adelante y datos."""
    Q, h = R; zt = np.percentile(P[:, 2], 90); xm = np.median(P[:, 0]); mejor = {}; n = len(vol); tot = np.maximum(np.bincount(C, minlength=n), 1)
    for a in np.arange(-.4, 1.01, .2):
        for b in (-.4, -.2, 0, .2, .4):
            f = P[:, 1] - a * (P[:, 2] - zt) - b * (P[:, 0] - xm); g = Q[:, 1] - a * (Q[:, 2] - zt) - b * (Q[:, 0] - xm)
            k = np.floor((g - y0) / .5).astype(int); ok = (k >= 0) & (k < 44); m = np.bincount(k[ok], minlength=44); s = np.bincount(k[ok], weights=h[ok], minlength=44) / np.maximum(m, 1)
            for i in range(6, 40):                                             # 3 a 20 mm por delante del conducto
                if m[i] < .35 * m.max(): continue
                y = y0 + i * .5 + .25; d = np.bincount(C, weights=f > y, minlength=n) / tot; corte = float((np.minimum(d, 1 - d) * vol).sum() / max(1, m[i] * 2 * esp ** 3))
                p = s[i] - .12 * corte - .5 * ((i * .5 + .25 - 10.5) / 7) ** 2 - .12 * (a - .3) ** 2 - .15 * b * b
                if i not in mejor or p > mejor[i][0]: mejor[i] = (p, d, dict(hueso=round(float(s[i]), 2), corte=round(corte, 2), y=round(i * .5 + .25, 1), a=round(float(a), 1), b=b))
    return mejor

def clasificar(F, zm):
    """Reglas IFAC. F: medidas de cada celda por delante de la lamela basal (mm; alturas desde la salida del frontal; dl, dy: hacia afuera y adelante del drenaje). zm: altura del meato medio."""
    nom = {}; F = {i: f for i, f in F.items() if f['vol'] >= (100 if f['orb'] > .3 else 40) and f['radio'] >= 1.3}; entra = lambda f: f['sec'] or f['z1'] > 2 and f['roce'] >= 15
    septal = [i for i, f in F.items() if f['dl'] < -1 and -f['dl'] > abs(f['dy']) and f['x'] < 8 and f['z'] > -9 and f['dist'] < 6]
    orb = [i for i, f in F.items() if i not in septal and f['orb'] > .3 and f['vol'] >= 100 and f['dy'] < 3 and f['z1'] > -5]
    antes = [i for i, f in F.items() if i not in septal + orb and f['dist'] < 9 and f['y'] > 18.5 and (f['x'] >= 7 or f['dl'] > 0) and (f['dy'] > 0 or f['dl'] > 1 and f['dy'] > -.7 * f['dl'])]
    detras = [i for i in F if i not in septal + orb + antes and (F[i]['dy'] < 0 and (F[i]['x'] >= 7 or F[i]['dl'] > -2.5) or F[i]['sec'])]   # lo que queda adentro y adelante suele ser concha bullosa
    for i in septal: nom[i] = 'septal'
    for i in orb: nom[i] = 'supraorbitaria'
    if antes:                                                                  # la más baja es el agger nasi; las que están a su misma altura son parte de él
        a = min((i for i in antes if not F[i]['sec']), key=lambda i: F[i]['z'], default=None)
        for i in antes:
            f = F[i]; mismo = a is not None and (i == a or f['z'] < F[a]['z1'] and not entra(f))
            nom[i] = 'agger' if mismo and not (entra(f) and i != a) else 'supraaggerfrontal' if entra(f) else 'supraagger'
    bajas = [i for i in detras if F[i]['z0'] < .55 * zm and not F[i]['sec']]
    b = max(bajas, key=lambda i: F[i]['vol'], default=None)
    if b is not None: nom[b] = 'bulla'
    for i in detras:
        f = F[i]
        if i == b: continue
        if entra(f): nom[i] = 'suprabullafrontal'
        elif b is not None and f['z'] > F[b]['z'] + 2.5 and f['z1'] > F[b]['z1'] - 2 and f['y'] > F[b]['y'] - 7: nom[i] = 'suprabulla'
    return nom

def nombrar(c, avisos):
    """c: lo que ya calculó nucleo.analizar. Devuelve máscaras por nombre, la lista de celdas y el límite anterior/posterior de cada lado."""
    esp, w, vol, velada, et, fr, orbita, mid = (c[k] for k in ('esp', 'w', 'vol', 'velada', 'et', 'fr', 'orbita', 'mid')); mm = 1 / esp; n = len(vol); E, lista, limite = {}, [], {}; b = c['craneo']
    cen0, R = (b['cen'], b['R']) if b else (np.array([mid, c['ye'], w.shape[2] / 2]), np.eye(3)); girar = lambda q: (np.asarray(q, float) - cen0) @ R * esp   # mm: x a la derecha, y adelante, z arriba
    objs = nd.find_objects(w); rng = np.random.default_rng(0)
    def puntos(i, tope=1500):
        s = objs[i - 1]; q = np.argwhere(w[s] == i) + [t.start for t in s]; return girar(q if len(q) <= tope else q[rng.choice(len(q), tope, replace=False)])
    cx = girar(np.vstack([[0, 0, 0], nd.center_of_mass(w > 0, w, np.arange(1, n))]))[:, 0]
    D = {}
    for l in (-1, 1):
        ids = [i for i in np.flatnonzero(et) if cx[i] * l > 0]; paso = list(c['paso'].get(l, []))
        if not ids: continue
        pts = {i: puntos(i) * [l, 1, 1] for i in ids + paso}                     # x hacia afuera en los dos lados
        y0 = (b['conducto'][l] - b['n0'][1]) * esp if b and l in b['conducto'] else girar([[mid, c['ye'], cen0[2]]])[0, 1] + 2
        ids = [i for i in ids if not (pts[i][:, 0].mean() > 19 and pts[i][:, 1].mean() < y0 + 3)]   # detrás del maxilar no hay etmoides
        # ----- lamela basal -----
        todas = ids + paso; caja = np.isin(w, todas); s = nd.find_objects(caja.astype(int))[0]; s = tuple(slice(max(0, t.start - 6), t.stop + 6) for t in s); r = 2.4 * mm
        zona = nd.distance_transform_edt(nd.distance_transform_edt(~caja[s]) <= r) > r; zona |= caja[s]; g = nd.maximum_filter(np.where(c['pared'][s], 1., 0.), 2)
        q = np.argwhere(zona); h = g[zona]; t = rng.choice(len(q), min(len(q), 60000), replace=False); q = girar(q[t] + [x.start for x in s]) * [l, 1, 1]
        P = np.concatenate([pts[i] for i in ids]); C = np.concatenate([np.full(len(pts[i]), j) for j, i in enumerate(ids)])
        D[l] = (ids, paso, pts, y0, s, zona, lamela_basal(P, C, vol[ids], (q, h[t]), esp, y0))
    # las dos lamelas se eligen juntas: suelen estar a una distancia parecida del conducto óptico
    pares = [(sum(D[l][6][i][0] for l, i in zip(D, x)) - (.25 * ((x[0] - x[1]) * .5 / 4) ** 2 if len(x) == 2 else 0), x) for x in ([(i, j) for i in D[-1][6] for j in D[1][6]] if len(D) == 2 else [(i,) for l in D for i in D[l][6]])]
    elegida = dict(zip(D, max(pares)[1])) if pares else {}; duda = {}
    for j, l in enumerate(D if pares else []):                                 # ¿hay otra lámina, a 2,5 mm o más, casi igual de buena?
        otra = max((q for q, x in pares if abs(x[j] - elegida[l]) >= 5), default=-9); r = D[l][6][elegida[l]]; duda[l] = max(pares)[0] - otra, bool(max(pares)[0] - otra < .06 or r[2]['hueso'] < .3)
    for l, (ids, paso, pts, y0, s, zona, cand) in D.items():
        k = LADO[l]; res = cand.get(elegida.get(l)); ant = {i: res is None or res[1][j] > .5 for j, i in enumerate(ids)}; ant.update({i: True for i in paso}); VER and print(k, res and (res[0], res[2]), duda.get(l))
        c.setdefault('_nom', {}); c.setdefault('_ant', {}).update(ant); post = [i for i in ids if not ant[i]]; dl = [i for i in ids if ant[i]]
        # ----- lámina entre los dos grupos -----
        if dl and post:
            W = w[s]; dp, da = (nd.distance_transform_edt(~np.isin(W, x)) for x in (post, dl + paso)); cerca = da <= dp; F = (cerca != nd.minimum_filter(cerca, 3)) | (cerca != nd.maximum_filter(cerca, 3))
            M = np.zeros(w.shape, bool); M[s] = F & (np.maximum(da, dp) < 3.2 * mm) & (zona | (c['L'][s] > -400)); E['basal_' + k] = M; limite[k] = dict(conducto_mm=res[2]['y'], dudosa=duda[l][1])
        # ----- recorrido del drenaje como referencia -----
        nom = {}; m = l if l in c['ruta'] else -l                               # sin frontal de este lado, se usa el recorrido del otro en espejo
        if m in c['ruta']:
            p = girar(nd.gaussian_filter1d(c['ruta'][m].astype(float), 2 * mm, axis=0, mode='nearest')) * [m, 1, 1]; zo, zm = p[0, 2], p[-1, 2]
            frontal = c['Fr'].get(l); df = nd.distance_transform_edt(~frontal[s]) * esp if frontal is not None else None
            principal = max(c['fr'][l], key=lambda i: vol[i]) if len(c['fr'][l]) else 0; F = {}
            sec = [i for i in c['fr'][l] if i != principal and vol[i] > 80 and vol[i] < .7 * vol[principal]]
            for i in sec: pts[i] = puntos(i) * [l, 1, 1]
            for i in dl + sec:
                q = pts[i]; d = np.linalg.norm(q[:, None] - p[None, ::3], axis=2); dm = d.min(1); c0 = q[dm < dm.min() + 6].mean(0); a = p[np.argmin((((p - c0) * [1, 1, 1.5]) ** 2).sum(1))]
                sb = objs[i - 1]; Z = np.argwhere(w[s] == i); alto = girar(Z + [x.start for x in s])[:, 2] > zo + 1; roce = float((df[tuple(Z[alto].T)] < 2).sum() * esp ** 3 / 1.5) if df is not None and alto.any() else 0.
                bajo = nd.map_coordinates(np.maximum.accumulate(orbita[s], 2).astype(np.float32), Z.T, order=0).mean()   # fracción de la celda con órbita justo debajo
                F[i] = dict(vol=round(float(vol[i])), dist=round(float(dm.min()), 1), dl=round(float(c0[0] - a[0]), 1), dy=round(float(c0[1] - a[1]), 1), x=round(float(q[:, 0].mean()), 1), y=round(float(q[:, 1].mean() - y0), 1), z0=round(float(np.percentile(q[:, 2], 3) - zo), 1), z=round(float(q[:, 2].mean() - zo), 1), z1=round(float(np.percentile(q[:, 2], 97) - zo), 1), roce=round(roce), radio=round(float(nd.distance_transform_edt(np.pad(w[sb] == i, 1)).max() * esp), 1), orb=round(float(bajo), 2), sec=i in sec)
            nom = clasificar(F, zm - zo)
            if VER: print(k, 'meato', round(zm - zo, 1), 'yo', round(p[0, 1] - y0, 1), 'ym', round(p[-1, 1] - y0, 1), 'xo', round(p[0, 0], 1), 'paso', paso, 'fr', list(c['fr'][l]), 'espejo' * (m != l))
            for i, f in sorted(F.items(), key=lambda t: -t[1]['y']) if VER else []: print('  ', i, nom.get(i), f)
        c['_nom'].update(nom)
        for t in (0, 1):
            v = '_vel_' if t else '_'
            for x in NOMBRES:
                q = [i for i, y in nom.items() if y == x and velada[i] == t]
                if q: E[f'celda_{x}{v}{k}'] = np.isin(w, q); lista.append(dict(lado=k, clave=x, nombre=NOMBRES[x], velada=bool(t), volumen_ml=round(float(vol[q].sum()) / 1000, 2)))
            E[f'etmoides_ant{v}{k}'] = np.isin(w, [i for i in dl if i not in nom and velada[i] == t]); E[f'etmoides_post{v}{k}'] = np.isin(w, [i for i in post if velada[i] == t])
        if k in limite and duda[l][1]: avisos.append(f'Lamela basal, lado {TEXTO[l]}: dudosa. Revisá en el sagital el límite entre etmoides anterior y posterior.')
        if k not in limite: avisos.append(f'Lamela basal, lado {TEXTO[l]}: no se distinguió; no se separó el etmoides anterior del posterior.')
    return E, lista, limite
