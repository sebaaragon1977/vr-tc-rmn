"""Lectura del recorrido del drenaje frontal: calibre a lo largo del trayecto, punto más estrecho y qué celdas lo rodean. Lo usa nucleo.py."""
import numpy as np, scipy.ndimage as nd

LUGAR = dict(delante='por delante', detras='por detrás', dentro='por dentro', fuera='por fuera')

def calibre(L, p, esp, radio=6., paso=.3, aire=-450):
    """En cada punto, corte perpendicular al trayecto: diámetro del mayor círculo de aire que entra en la luz que lo contiene. 0 si ahí no hay aire."""
    t = np.gradient(nd.gaussian_filter1d(p, 1.5 / esp, axis=0, mode='nearest'), axis=0); t /= np.maximum(np.linalg.norm(t, axis=1, keepdims=True), 1e-6)
    g = np.arange(-radio, radio + paso / 2, paso) / esp; U, V = np.meshgrid(g, g, indexing='ij'); m = len(g) // 2; cerca = np.hypot(U, V) * esp; out = []
    for q, d in zip(p, t):
        a = np.cross(d, [0, 0, 1.] if abs(d[2]) < .9 else [1., 0, 0]); a /= np.linalg.norm(a); b = np.cross(d, a)
        A = nd.map_coordinates(L, (q + U[..., None] * a + V[..., None] * b).transpose(2, 0, 1), order=1, mode='nearest') < aire
        lab, _ = nd.label(A); k = lab[m, m]
        if not k: r = np.where(A, cerca, 99); i = np.unravel_index(np.argmin(r), r.shape); k = lab[i] if r[i] < 1 else 0   # el trayecto puede rozar la pared
        if not k: out.append(0.); continue
        D = nd.distance_transform_edt(np.pad(lab == k, 1))[1:-1, 1:-1] * paso; out.append(float(2 * D[cerca < 3].max()))   # la luz que toca al trayecto, no la de un seno vecino
    return np.array(out)

def leer(L, p, esp, mascaras, lado, R):
    """p: trayecto desde la salida del frontal, en vóxeles. mascaras: celdas con nombre de ese lado. R: ejes de la cabeza enderezada."""
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))] * esp; d = calibre(L, p, esp); d = nd.median_filter(d, 3, mode='nearest'); util = (s > 1) & (p[:, 2] > p[-1, 2] + .3 * (p[0, 2] - p[-1, 2])) & (d > 0)   # el receso; más abajo es la hendidura del meato medio
    sin = []; lab, n = nd.label(d == 0)
    for j in range(1, n + 1):
        x = np.flatnonzero(lab == j); g = s[min(x[-1] + 1, len(s) - 1)] - s[x[0]]
        if g >= .6: sin.append(dict(i=int(x[len(x) // 2]), a_mm=round(float(s[x[0]]), 1), largo=round(float(g), 1)))
    if not util.any(): return dict(sin_aire=sin)
    i = int(np.flatnonzero(util)[np.argmin(d[util])]); q = p[i]; vecinas = []
    for nombre, M in mascaras.items():
        o = np.maximum(np.floor(q - 8 / esp).astype(int), 0); c = np.argwhere(M[tuple(slice(a, a + int(16 / esp) + 1) for a in o)])
        if not len(c): continue
        v = (c + o - q) @ R * esp * [lado, 1, 1]; r = np.linalg.norm(v, axis=1); k = r < r.min() + 2
        if r.min() > d[i] / 2 + 3: continue
        x, y, _ = v[k].mean(0); vecinas.append((float(r.min()), nombre, ('delante' if y > 0 else 'detras') if abs(y) >= abs(x) else ('fuera' if x > 0 else 'dentro')))
    return dict(sin_aire=sin, i=i, a_mm=round(float(s[i]), 1), mm=round(float(d[i]), 1), perfil=[[round(float(a), 1), round(float(b), 1)] for a, b in zip(s[::2], d[::2])], vecinas=[dict(nombre=n, lugar=LUGAR[l]) for _, n, l in sorted(vecinas)[:3]])
