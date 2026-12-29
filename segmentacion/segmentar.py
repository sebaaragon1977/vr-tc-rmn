#!/usr/bin/env python3
"""Segmentación automática de una TC de senos para el visor.

    python segmentar.py CARPETA_DICOM salida.vrseg      (también acepta .nii / .nii.gz)

Todo corre en esta computadora: el estudio no se sube a ningún lado.
1) Redes de TotalSegmentator (Apache 2.0): ojos, nervio óptico, fosa nasal, maxilares, frontal, carótida cervical, mandíbula.
2) Geometría propia: separa las celdas de aire, nombra etmoides y esfenoides, busca el drenaje del frontal
   y ordena las celdas del receso según de qué lado del drenaje quedan.
3) Estimaciones (marcadas como tales): carótida petrosa y paraselar, maxilar interna.
"""
import argparse, glob, gzip, json, os, struct, sys, time, urllib.request, zipfile
from pathlib import Path
import numpy as np, scipy.ndimage as nd
from skimage.graph import MCP_Geometric
from skimage.measure import marching_cubes
from skimage.segmentation import watershed

URL = 'https://github.com/wasserth/TotalSegmentator/releases/download'
REDES = {'cavidades': ('v2.3.0-weights', 'Dataset775_head_glands_cavities_492subj'), 'vasos': ('v2.3.0-weights', 'Dataset776_headneck_bones_vessels_492subj'),
         'senos': ('v2.5.0-weights', 'Dataset115_mandible'), 'orbita': ('v2.4.0-weights', 'Dataset351_oculomotor_muscles_18subj')}
MODELOS = Path(os.environ.get('VISOR_MODELOS', Path.home() / '.visor-modelos'))

# ---------- Lectura ----------
def leer(ruta):
    import SimpleITK as sitk
    if os.path.isdir(ruta):
        mejor = []
        for d, _, _ in os.walk(ruta):
            for s in sitk.ImageSeriesReader.GetGDCMSeriesIDs(d) or []:
                f = sitk.ImageSeriesReader.GetGDCMSeriesFileNames(d, s)
                if len(f) > len(mejor): mejor = f
        if not mejor: sys.exit('No encontré una serie DICOM en esa carpeta.')
        r = sitk.ImageSeriesReader(); r.SetFileNames(mejor); im = r.Execute()
    else: im = sitk.ReadImage(ruta)
    im = sitk.DICOMOrient(sitk.Cast(im, sitk.sitkFloat32), 'LPS'); e = np.array(im.GetSpacing()); esp = float(np.clip(e.min(), .5, .6))
    if e.max() > 1.5: print(f'Atención: cortes de {e.max():.1f} mm. Para el receso frontal conviene 1 mm o menos.')
    n = [int(round(s * q / esp)) for s, q in zip(im.GetSize(), e)]
    if max(abs(e - esp)) > 1e-3: im = sitk.Resample(im, n, sitk.Transform(), sitk.sitkLinear, im.GetOrigin(), [esp] * 3, im.GetDirection(), -1000.)
    # de aquí en más: ejes x hacia la derecha del paciente, y hacia adelante, z hacia arriba (índices), y `a_lps` para volver a mm
    v = sitk.GetArrayFromImage(im).transpose(2, 1, 0)[::-1, ::-1]; N = np.array(v.shape)
    M = np.eye(4); M[:3, :3] = np.array(im.GetDirection()).reshape(3, 3) * esp; M[:3, 3] = im.GetOrigin()
    F = np.diag([-1., -1, 1, 1]); F[:2, 3] = N[:2] - 1
    return np.ascontiguousarray(np.clip(v, -1000, 3000)), esp, M @ F

# ---------- Redes ----------
def red(nombre, c, esp, disp):
    import torch
    os.environ.update({k: str(MODELOS) for k in ('nnUNet_raw', 'nnUNet_preprocessed', 'nnUNet_results')})
    from nnunetv2.inference.predict_from_raw_data import nnUNetPredictor
    ver, carp = REDES[nombre]
    if not (MODELOS / carp).exists():
        print(f'Descargando el modelo "{nombre}" (230 MB, solo la primera vez)'); MODELOS.mkdir(parents=True, exist_ok=True)
        z, _ = urllib.request.urlretrieve(f'{URL}/{ver}/{carp}.zip'); zipfile.ZipFile(z).extractall(MODELOS); os.remove(z)
    p = nnUNetPredictor(use_mirroring=False, perform_everything_on_device=disp == 'cuda', device=torch.device(disp), allow_tqdm=True)
    p.initialize_from_trained_model_folder(glob.glob(str(MODELOS / carp / '*__3d*'))[0], use_folds=(0,), checkpoint_name='checkpoint_final.pth')
    s = p.predict_single_npy_array(c.astype(np.float32).transpose(2, 1, 0)[None], {'spacing': [esp] * 3}, None, None, False)
    return s.transpose(2, 1, 0).astype(np.uint8)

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

def camino(C, src, dst):
    m = MCP_Geometric(C); cost, _ = m.find_costs(np.argwhere(src), np.argwhere(dst), find_all_ends=False); D = np.argwhere(dst)
    return np.array(m.traceback(tuple(D[np.argmin(cost[dst])])))

def suavizar(p, s=2.):
    q = nd.gaussian_filter1d(p.astype(float), s, axis=0, mode='nearest'); q[0], q[-1] = p[0], p[-1]; return q

LADO = {-1: 'izq', 1: 'der'}; TEXTO = {-1: 'izquierdo', 1: 'derecho'}

def analizar(v, esp, S):
    """v: TC en la caja facial. S: salidas de las redes. Devuelve máscaras, líneas y avisos."""
    cav, vas, sen, orb = S['cavidades'], S['vasos'], S['senos'], S['orbita']; mm = 1 / esp; X = np.arange(v.shape[0])[:, None, None]; Z = np.arange(v.shape[2])
    E, lineas, avisos, info = {}, {}, [], {}
    if not np.isin(cav, (14, 15)).any(): sys.exit('No reconocí la fosa nasal: ¿la TC incluye los senos?')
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
    L9 = np.maximum(nd.gaussian_filter(v, .6), -1000); w = cuencas(L9, -900, 100); n = w.max() + 1
    vol = np.bincount(w.ravel(), minlength=n) * esp ** 3; cen = np.vstack([[0, 0, 0], nd.center_of_mass(w > 0, w, np.arange(1, n))])
    frac = lambda M: np.bincount(w[M], minlength=n) * esp ** 3 / np.maximum(vol, 1e-9)
    fn, fm, ff, fc = frac(nas), frac(sen == 5), frac(sen == 6), frac(cab)
    libre = np.arange(n) > 0; libre &= (fc > .5) & (fn < .35) & (fm < .2)
    # frontal: celdas que la red reconoce como frontal, de cada lado de su tabique
    fr = {l: np.flatnonzero(libre & (ff > .5) & ((cen[:, 0] - mid) * l > 0)) for l in (-1, 1)}
    # esfenoides: celdas que llegan más atrás que el comienzo de la rinofaringe
    yr = np.argwhere(cav == 11)[:, 1].max() if (cav == 11).any() else np.argwhere(nas)[:, 1].min() + 6 * mm
    lim = nd.find_objects(w); atras = np.array([9999] + [s[1].start if s else 9999 for s in lim])
    esf = np.flatnonzero(libre & (atras < yr - 3 * mm) & (abs(cen[:, 0] - mid) * esp < 25) & (cen[:, 1] < yr + 9 * mm) & (vol > 60) & (ff < .1))
    me = np.isin(w, esf); ye = np.percentile(np.argwhere(me)[:, 1], 98) if me.any() else yr + 10 * mm
    if not me.any(): avisos.append('No se encontró aire en el esfenoides.')
    for l in (-1, 1): E['esfenoides_' + LADO[l]] = np.isin(w, [i for i in esf if (cen[i, 0] - mid) * l > 0])
    yf = np.argwhere(sen == 6)[:, 1].min() if (sen == 6).any() else ye + 36 * mm

    # ---------- Drenaje del frontal ----------
    L = nd.gaussian_filter(v, .4); dA = nd.distance_transform_edt(L < -500) * esp
    base = 1 + 40 * np.clip((L + 930) / 700, 0, 3) ** 1.5 + 3 / (dA * mm + .5); base[~cab] = 1e4; base[me] = 1e4
    ylim = int(ye + .4 * (yf - ye)); ruta = {}; receso = {}; usados = set(esf)
    for l in (-1, 1):
        k = LADO[l]; M = (sen == 5) & ((X - mid) * l > 0); lab, q = nd.label(M)
        if q: M = lab == 1 + np.argmax(np.bincount(lab.ravel())[1:])
        E['maxilar_' + k] = M
        if not len(fr[l]): avisos.append(f'Frontal {TEXTO[l]}: sin aire reconocible (ausente, hipoplásico u ocupado); no se calcula su drenaje.'); continue
        usados |= set(fr[l]); F = np.isin(w, fr[l])
        techo = np.argwhere(M)[:, 2].max() if M.any() else int(np.argwhere(nas)[:, 2].max() - 11 * mm); z0 = max(0, int(techo - 17 * mm))
        meato = nas & (med * l > 6) & (Z > z0) & (Z < techo) & (L < -750); meato[:, :ylim] = 0
        if not meato.any(): avisos.append(f'Lado {TEXTO[l]}: no se ubicó el meato medio.'); continue
        C = base.copy(); C[(sen == 5)] = 1e4; C[nas & (abs(med) < 6)] = 1e4      # la hendidura olfatoria no es la vía
        C[~F & (med * l < 2.5)] = 1e4; C[:, :ylim] = 1e4; C[np.isin(w, fr[-l])] = 1e4; C[:, :, :z0] = 1e4; C[meato] = np.minimum(C[meato], base[meato])
        s = np.zeros_like(F); s[np.unravel_index(np.argmax(np.where(F, dA, 0)), F.shape)] = 1
        p = camino(C, s, meato); t = tuple(p.T); peor = float(L[t].max()); costo = float(C[t].max())
        z6 = sen[t] == 6; j = int(np.flatnonzero(z6)[-1]) if z6.any() else len(p) // 4   # sale del frontal
        rad = dA[t]; e = max(2, len(p) - 4); est = j + int(np.argmin(rad[j:e])) if e > j else j
        largo = float(np.linalg.norm(np.diff(suavizar(p[j:]), axis=0), axis=1).sum() * esp)
        dudoso = costo > 5e3 or peor > -450
        info['drenaje_' + k] = dict(largo_mm=round(largo, 1), diametro_min_mm=round(float(2 * rad[est]), 1), ocupacion_max=round(peor), dudoso=bool(dudoso))
        if dudoso: avisos.append(f'Drenaje frontal {TEXTO[l]}: no hay aire continuo en todo el recorrido; el trayecto es dudoso.')
        ruta[l] = p; lineas['drenaje_' + k] = suavizar(p); info['drenaje_' + k]['estrecho'] = p[est].tolist()
        # parte del frontal por debajo de su piso = receso
        zp = p[j][2]; bajo = F & (sen != 6) & (Z < zp)
        cerca = np.ones(F.shape, bool); cerca[tuple(p[j:].T)] = 0; cerca = nd.distance_transform_edt(cerca) * esp
        cuenta = np.bincount(w[t], minlength=n) * esp; paso = [i for i in np.flatnonzero(cuenta > 2.4) if i and i not in fr[l] and libre[i]]
        D = (bajo & (cerca < 4) | np.isin(w, paso)) & (L < -450) | (cerca < 1.2) & (L < -450) & (sen != 6)
        E['frontal_' + k], E['drenaje_' + k] = F & ~D, D
        receso[l] = (cerca, paso, j)
    # ---------- Celdas del receso, según de qué lado del drenaje quedan ----------
    lista = []
    for l, (cerca, paso, j) in receso.items():
        p = ruta[l][j:]; dist = nd.minimum(cerca, w, np.arange(n)); zlo = p[-1][2] + 2 * mm
        for i in np.flatnonzero(libre & (vol > 25) & (dist < 4) & (ff < .5) & (cen[:, 2] > zlo)):
            if i in usados or i in paso or (cen[i, 0] - mid) * l < 0: continue
            q = np.argwhere(w == i); c0 = q[cerca[w == i] < dist[i] + 6].mean(0); a = p[np.argmin((((p - c0) * [1, 1, 1.5]) ** 2).sum(1))]
            dl, dy = (c0[0] - a[0]) * l * esp, (c0[1] - a[1]) * esp
            pos = ('anterior' if dy > 0 else 'posterior') if abs(dy) >= abs(dl) else ('lateral' if dl > 0 else 'medial')
            usados.add(i); lista.append(dict(lado=LADO[l], posicion=pos, volumen_ml=round(float(vol[i]) / 1000, 2), dl=round(float(dl), 1), dy=round(float(dy), 1), centro=cen[i].round().tolist()))
            cl = f'celda_{pos}_{LADO[l]}'; E[cl] = E.get(cl, False) | (w == i)
        usados |= set(paso)
    # etmoides: el resto de las celdas entre las órbitas
    zmin = min([np.argwhere(E['maxilar_' + LADO[l]])[:, 2].max() for l in (-1, 1) if E['maxilar_' + LADO[l]].any()] or [0]) - 9 * mm
    et = libre & (vol > 15) & (abs(cen[:, 0] - mid) * esp < 24) & (cen[:, 1] > ye - 4 * mm) & (cen[:, 1] < yf + 8 * mm) & (cen[:, 2] > zmin) & (ff < .3); et[list(usados)] = False
    for l in (-1, 1): E['etmoides_' + LADO[l]] = np.isin(w, np.flatnonzero(et & ((cen[:, 0] - mid) * l > 0)))
    info['celdas_receso'] = lista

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
    return E, lineas, avisos, info

# ---------- Salida ----------
GRUPOS = [('ojo', 'Ojo', 'Ojos', 'e8eef2', 'buena'), ('optico', 'Nervio óptico', 'Nervio óptico', 'f7e463', 'buena'),
          ('carotida', 'Carótida interna', 'Carótida interna', 'e23b3b', 'buena'), ('carotida_est', 'Carótida interna', 'Carótida interna', 'ff8a7a', 'estimada'),
          ('maxint_est', 'Arteria maxilar interna', 'Maxilar interna', 'ff5fa2', 'estimada'), ('maxilar', 'Seno maxilar', 'Senos maxilares', '4f9fe0', 'buena'),
          ('etmoides', 'Celdas etmoidales', 'Etmoides', '58c48f', 'media'), ('esfenoides', 'Seno esfenoidal', 'Esfenoides', 'a07be8', 'media'),
          ('frontal', 'Seno frontal', 'Seno frontal', '35c5d6', 'media'), ('drenaje', 'Drenaje frontal', 'Drenaje frontal', 'ffffff', 'media'),
          ('celda_anterior', 'Celdas anteriores del receso', 'Celdas anteriores', 'ffa52e', 'media'), ('celda_posterior', 'Celdas posteriores del receso', 'Celdas posteriores', 'b8e04a', 'media'),
          ('celda_medial', 'Celdas mediales del receso', 'Celdas mediales', 'ff6ee0', 'media'), ('celda_lateral', 'Celdas laterales del receso', 'Celdas laterales', 'c98a5a', 'media')]
RADIO = {'carotida_est': 2.4, 'maxint_est': 1.3}

def guardar(ruta, forma, esp, a_lps, E, lineas, avisos, info):
    lps = lambda p: (np.c_[p, np.ones(len(p))] @ a_lps.T)[:, :3]
    G = np.zeros(forma, np.uint8); estr, blob = [], bytearray()
    def meter(a): i = len(blob); b = a.tobytes(); blob.extend(b); blob.extend(b'\0' * (-len(b) % 4)); return [i, int(a.size)]
    for clave, nom, grupo, color, conf in GRUPOS:
        for k in ('izq', 'der'):
            c = f'{clave}_{k}'; M = E.get(c); T = lineas.get(c); it = None
            if clave in RADIO and T is not None:                                   # línea estimada: tubo
                M = np.ones(forma, bool); M[tuple(np.clip(np.round(T), 0, np.array(forma) - 1).astype(int).T)] = 0; M = nd.distance_transform_edt(M) * esp < RADIO[clave]
            if M is None or not np.any(M): continue
            i = len(estr) + 1; G[M & (G == 0)] = i; o = nd.find_objects(M.astype(int))[0]; o = tuple(slice(max(0, s.start - 3), s.stop + 3) for s in o)
            f = nd.gaussian_filter(np.pad(M[o].astype(np.float32), 1), .8); volu = M.sum() * esp ** 3
            V, C, _, _ = marching_cubes(f, .45, step_size=2 if volu > 4000 else 1); V = lps(V - 1 + [s.start for s in o]); lo, hi = V.min(0), V.max(0)
            it = dict(id=i, clave=c, nombre=f'{nom} {"izquierdo" if k == "izq" else "derecho"}', grupo=grupo, color=color, confianza=conf, volumen_ml=round(float(volu / 1000), 2), lo=lo.tolist(), hi=hi.tolist(),
                      v=meter(np.round((V - lo) / np.maximum(hi - lo, 1e-6) * 65535).astype('<u2')), c=meter(C.astype('<u4')))
            estr.append(it)
    rec = {}
    for k in ('izq', 'der'):
        d = info.get('drenaje_' + k)
        if d: d['estrecho_lps'] = lps(np.array([d.pop('estrecho')], float))[0].round(2).tolist(); rec[k] = dict(puntos=lps(lineas['drenaje_' + k]).round(2).tolist(), **d)
    o = nd.find_objects((G > 0).astype(int))[0]; g = G[o]; M = a_lps.copy(); M[:3, 3] = lps(np.array([[s.start for s in o]], float))[0]
    cab = dict(version=1, estructuras=estr, drenaje=rec, celdas=[{a: b for a, b in c.items() if a != 'centro'} for c in info.get('celdas_receso', [])], avisos=avisos,
               etiquetas=dict(dims=list(g.shape), matriz=M[:3].ravel().tolist(), datos=meter(np.asfortranarray(g).ravel('F'))))
    j = json.dumps(cab, ensure_ascii=False).encode(); j += b' ' * (-(8 + len(j)) % 4)
    with gzip.GzipFile(ruta, 'wb', 9, mtime=0) as z: z.write(b'VSEG' + struct.pack('<I', len(j)) + j + bytes(blob))
    return cab

def main():
    a = argparse.ArgumentParser(); a.add_argument('estudio'); a.add_argument('salida'); a.add_argument('--redes', help='archivo .npz donde guardar o reusar las salidas de las redes'); a = a.parse_args(); t = time.time()
    v, esp, M = leer(a.estudio); print('Volumen', v.shape, f'{esp:.2f} mm')
    if a.redes and os.path.exists(a.redes): z = np.load(a.redes); S = {k: z[k] for k in REDES}; lo, hi = z['lo'], z['hi']
    else:
        import torch
        disp = 'cuda' if torch.cuda.is_available() else 'cpu'
        # caja facial: primero la franja central y anterior de la cabeza, después alrededor de la fosa nasal
        print('Buscando la cara'); hueso = np.argwhere(v[::4, ::4, ::4] > 350) * 4
        if not len(hueso): sys.exit('No reconocí hueso en el estudio.')
        x, y = np.median(hueso[:, 0]), np.percentile(hueso[:, 1], 99.8)
        l0 = np.array([max(0, x - 45 / esp), max(0, y - 110 / esp), 0]).astype(int); h0 = np.array([min(v.shape[0], x + 45 / esp), min(v.shape[1], y + 35 / esp), v.shape[2]]).astype(int)
        q = red('cavidades', v[tuple(slice(*s) for s in zip(l0, h0))], esp, disp); w = np.argwhere(np.isin(q, (14, 15)))
        if len(w) * esp ** 3 < 3000: sys.exit('No reconocí la fosa nasal: ¿la TC incluye los senos?')
        c = np.median(w, 0) + l0; r = np.array([[73, 73], [72, 48], [35, 95]]) / esp; lo = np.maximum(0, c - r[:, 0]).astype(int); hi = np.minimum(v.shape, c + r[:, 1]).astype(int); S = {}
        for k in REDES: print('Red:', k); S[k] = red(k, v[tuple(slice(*s) for s in zip(lo, hi))], esp, disp)
        if a.redes: np.savez_compressed(a.redes, lo=lo, hi=hi, **S)
    c = v[tuple(slice(*s) for s in zip(lo, hi))]; T = np.eye(4); T[:3, 3] = lo; E, li, av, info = analizar(c, esp, S); cab = guardar(a.salida, c.shape, esp, M @ T, E, li, av, info)
    for s in cab['estructuras']: print(f"  {s['clave']:24s}{s['volumen_ml']:8.2f} ml  confianza {s['confianza']}")
    for k, d in cab['drenaje'].items(): print('  drenaje', k, {x: y for x, y in d.items() if x != 'puntos'})
    for c in info['celdas_receso']: print('  celda', c)
    for x in av: print('  Aviso:', x)
    print(f'Listo en {time.time() - t:.0f} s: {a.salida} ({os.path.getsize(a.salida) / 1e6:.1f} MB)')

if __name__ == '__main__': main()
