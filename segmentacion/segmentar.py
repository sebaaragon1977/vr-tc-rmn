#!/usr/bin/env python3
"""Segmentación automática de una TC de senos, desde la computadora. Hace lo mismo que el botón Segmentar del visor.

    python segmentar.py CARPETA_DICOM salida.vrseg      (también acepta .nii / .nii.gz)

Todo corre en esta computadora: el estudio no se sube a ningún lado. El cálculo está en nucleo.py.
"""
import argparse, asyncio, glob, os, sys, time, urllib.request, zipfile
from pathlib import Path
import numpy as np
import nucleo

URL = 'https://github.com/wasserth/TotalSegmentator/releases/download'
MODELOS = Path(os.environ.get('VISOR_MODELOS', Path.home() / '.visor-modelos'))
CARPETAS = {'cavidades': ('v2.3.0-weights', 'Dataset775_head_glands_cavities_492subj'), 'vasos': ('v2.3.0-weights', 'Dataset776_headneck_bones_vessels_492subj'),
            'senos': ('v2.5.0-weights', 'Dataset115_mandible'), 'orbita': ('v2.4.0-weights', 'Dataset351_oculomotor_muscles_18subj')}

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
    e = np.array(im.GetSpacing()); R = np.array(im.GetDirection()).reshape(3, 3) * e
    if e.max() > 1.5: print(f'Atención: cortes de {e.max():.1f} mm. Para el receso frontal conviene 1 mm o menos.')
    q = np.clip(sitk.GetArrayFromImage(im).transpose(2, 1, 0), -1000, 3000).astype(np.float32)
    return q, np.c_[R, im.GetOrigin()], float(np.clip(e.min(), .5, .6)), float(e.max())

def cargar(nombre):
    """Red de nnU-Net lista para usar, con la salida reducida a las clases que hacen falta."""
    import torch
    os.environ.update({k: str(MODELOS) for k in ('nnUNet_raw', 'nnUNet_preprocessed', 'nnUNet_results')})
    from nnunetv2.inference.predict_from_raw_data import nnUNetPredictor
    ver, carp = CARPETAS[nombre]
    if not (MODELOS / carp).exists():
        print(f'Descargando el modelo "{nombre}" (230 MB, solo la primera vez)'); MODELOS.mkdir(parents=True, exist_ok=True)
        z, _ = urllib.request.urlretrieve(f'{URL}/{ver}/{carp}.zip'); zipfile.ZipFile(z).extractall(MODELOS); os.remove(z)
    p = nnUNetPredictor(use_mirroring=False, perform_everything_on_device=False, device=torch.device('cpu'))
    p.initialize_from_trained_model_folder(glob.glob(str(MODELOS / carp / '*__3d*'))[0], use_folds=(0,), checkpoint_name='checkpoint_final.pth')
    m = p.network; m.load_state_dict(p.list_of_parameters[0]); m.eval(); m.decoder.deep_supervision = False
    class Reducida(torch.nn.Module):
        def __init__(s): super().__init__(); s.m = m; r = nucleo.REDES[nombre]; s.si = [[c] if isinstance(c, int) else list(c) for c in r['clases']]; s.no = [i for i in range(r['total']) if i not in sum(s.si, [])]
        def forward(s, x): y = s.m(x); return torch.cat([y[:, g].amax(1, keepdim=True) for g in [s.no] + s.si], 1)
    return Reducida()

def main():
    a = argparse.ArgumentParser(); a.add_argument('estudio'); a.add_argument('salida'); a = a.parse_args(); t = time.time()
    import torch
    disp = 'cuda' if torch.cuda.is_available() else 'cpu'; q, A, esp, grueso = leer(a.estudio); v, M = nucleo.remuestrear(q, A, esp); print('Volumen', v.shape, f'{esp:.2f} mm'); act = {}
    async def correr(n, x):
        if n not in act: act.clear(); act[n] = cargar(n).to(disp)
        with torch.inference_mode(): return act[n](torch.from_numpy(x)[None, None].to(disp))[0].float().cpu().numpy()
    try: b, cab = asyncio.run(nucleo.segmentar(v, esp, M, correr, lambda n, i, k: print(f'\r{n}: {i + 1} de {k}   ', end='', flush=True), grueso=grueso))
    except nucleo.Aviso as e: sys.exit(str(e))
    Path(a.salida).write_bytes(b); print()
    for s in cab['estructuras']: print(f"  {s['clave']:24s}{s['volumen_ml']:8.2f} ml  confianza {s['confianza']}")
    for k, d in cab['drenaje'].items(): print('  drenaje', k, {x: y for x, y in d.items() if x != 'puntos'})
    for c in cab['celdas']: print('  celda', c)
    for x in cab['avisos']: print('  Aviso:', x)
    m = cab['medidas']
    for k, x in m['keros'].items(): print(f"  Keros {k}: {x['tipo']}, {x['mm']} mm, riesgo {x['riesgo']}")
    for k, x in m['arterias'].items():
        for q, y in x.items(): print(f"  Etmoidal {q} {k}: {y['estado']}", {c: y[c] for c in ('prof', 'conducto', 'colgante', 'dehiscencias') if c in y})
    print('  Lund-Mackay:', m['lund']['total'], {k: {c: x['puntos'] for c, x in m['lund'][k].items() if c != 'total'} for k in ('izq', 'der')})
    for x in m['avisos']: print('  Aviso:', x)
    print(f'Listo en {time.time() - t:.0f} s: {a.salida} ({len(b) / 1e6:.1f} MB)')

if __name__ == '__main__': main()
