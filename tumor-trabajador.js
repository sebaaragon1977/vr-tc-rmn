// Trabajador de Marcar un tumor: corre segmentacion/tumor.py con Pyodide. El estudio no sale del navegador. No usa la placa de video.
const raiz = new URL('./', import.meta.url).href; let py = null;
async function preparar(e) {
  const { loadPyodide } = await import('./lib/pyodide/pyodide.mjs'); py = await loadPyodide({ indexURL: raiz + 'lib/pyodide/' });
  await py.loadPackage(['numpy', 'scipy', 'scikit-image'], { messageCallback() {} });
  py.FS.writeFile('/home/pyodide/tumor.py', await (await fetch(raiz + 'segmentacion/tumor.py', { cache: 'no-cache' })).text());
  py.globals.set('_q', e.q); py.globals.set('_e', py.toPy({ dims: e.dims, matriz: e.matriz, lo: e.lo, hi: e.hi, grueso: e.grueso, calibrada: e.calibrada })); py.globals.set('_avance', p => postMessage({ tipo: 'avance', paso: p }));
  await py.runPythonAsync(`
import sys, warnings; sys.path.insert(0, '/home/pyodide'); warnings.simplefilter('ignore')
import numpy as np, tumor
_v = np.asarray(_q.to_py()).reshape(_e['dims'], order='F'); _q = None; _mem = {}`);
}
onmessage = async ({ data: d }) => {
  try {
    postMessage({ tipo: 'avance', paso: 'cargar' }); if (d.estudio) await preparar(d.estudio);
    py.globals.set('_p', py.toPy(d.pedido)); py.globals.set('_previo', d.previo ? new Uint8Array(d.previo) : undefined);
    const [t, r] = (await py.runPythonAsync(`
def _hacer():
    b = _previo.to_py().tobytes() if _previo is not None else None
    try: return ['ok', tumor.hacer(_v, _e['matriz'], _e['lo'], _e['hi'], _p['dentro'], _p['fuera'], _p['tol'], _p['fuga'], b, _e['grueso'], _e['calibrada'], _avance, _mem)[0]]
    except tumor.Aviso as e: return ['aviso', str(e)]
_hacer()`)).toJs();
    if (t === 'aviso') return postMessage({ tipo: 'error', texto: r, sigue: true }); const b = r.slice(); postMessage({ tipo: 'listo', archivo: b }, [b.buffer]);
  } catch (e) { console.error(e); postMessage({ tipo: 'error', texto: /memory|alloc/i.test(String(e?.message)) ? 'No alcanzó la memoria. Cerrá otras pestañas y programas, y probá de nuevo.' : 'Falló el cálculo del tumor. Probá con otro punto o recargá la página.' }); }
};
