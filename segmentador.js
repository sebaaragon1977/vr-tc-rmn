// Trabajador del botón Segmentar: corre las redes en la placa de video (WebGPU) y el cálculo de segmentacion/nucleo.py
// con Pyodide. El estudio llega por mensaje y no sale del navegador: lo único que se descarga son los modelos.
import { placa, Red } from './red3d.js';
const raiz = new URL('./', import.meta.url).href;
const decir = (paso, hecho = 0, total = 1) => postMessage({ tipo: 'avance', paso, hecho, total });

self.caches?.delete('visor-modelos-1').catch(() => {});                          // formato anterior
async function bajar(ruta, avisar) {                                        // los modelos quedan guardados para la próxima vez
  const url = raiz + ruta; let c = null, r = null; try { c = await caches.open('visor-modelos-2'); r = await c.match(url); } catch {}
  if (!r) {
    const f = await fetch(url + '?v=2'); if (!f.ok) throw new Error('No se pudieron descargar los modelos. Revisá la conexión y probá de nuevo.');
    const l = f.body.getReader(), p = []; let n = 0; for (;;) { const { done, value } = await l.read(); if (done) break; p.push(value); n += value.length; avisar?.(n); }
    const b = new Uint8Array(n); let i = 0; for (const x of p) { b.set(x, i); i += x.length; } try { await c?.put(url, new Response(b)); } catch {} return b.buffer;
  }
  return r.arrayBuffer();
}

let gpu = null, sesion = null, actual = '';
async function red(nombre) {
  if (actual === nombre) return sesion;
  sesion?.cerrar(); sesion = null; actual = '';
  const [pesos, m] = await Promise.all([bajar(`modelos/${nombre}.bin`, n => decir('modelo:' + nombre, n, 30.8e6)), fetch(raiz + `modelos/${nombre}.json`, { cache: 'no-cache' }).then(r => r.arrayBuffer())]);
  sesion = new Red(gpu, pesos, JSON.parse(new TextDecoder().decode(m))); actual = nombre; return sesion;
}

async function segmentar({ q, dims, matriz, lo, hi, esp, parche, grueso }) {
  decir('preparar'); gpu = await placa(); if (!gpu) throw new Error('Este navegador no puede usar la placa de video. Abrí esta página en Google Chrome, en la computadora.');
  const { loadPyodide } = await import('./lib/pyodide/pyodide.mjs'), py = await loadPyodide({ indexURL: raiz + 'lib/pyodide/' });
  await py.loadPackage(['numpy', 'scipy', 'scikit-image'], { messageCallback() {} });
  for (const f of ['nucleo.py', 'medidas.py', 'ifac.py', 'via.py']) py.FS.writeFile('/home/pyodide/' + f, await (await fetch(raiz + 'segmentacion/' + f, { cache: 'no-cache' })).text());
  const correr = async (nombre, p) => {
    const s = await red(nombre), b = p.getBuffer('f32'), x = new Float32Array(b.data), forma = [...b.shape]; b.release(); p.destroy?.();
    return s.evaluar(x, forma);
  };
  py.globals.set('_q', q); py.globals.set('_correr', correr); py.globals.set('_avance', (n, i, t) => decir(n, i, t)); py.globals.set('_d', py.toPy({ dims, matriz, lo, hi, esp, parche, grueso }));
  const sal = await py.runPythonAsync(`
import sys, warnings; sys.path.insert(0, '/home/pyodide'); warnings.simplefilter('ignore')
import numpy as np, nucleo
from pyodide.ffi import create_proxy
async def _hacer():
    global _q
    lo, hi = _d['lo'], _d['hi']; q = np.asarray(_q.to_py()).reshape(_d['dims'], order='F'); _q = None
    v, M = nucleo.remuestrear(q, _d['matriz'], _d['esp'], 0.); del q; v *= (hi - lo) / 255; v += lo; np.maximum(v, -1000, out=v)
    async def correr(n, x):
        p = create_proxy(x); r = await _correr(n, p); a = np.asarray(r.to_py(), np.float32); return a.reshape((-1,) + x.shape)
    try: return ['ok', (await nucleo.segmentar(v, _d['esp'], M, correr, _avance, tuple(_d['parche']), _d['grueso']))[0]]
    except nucleo.Aviso as e: return ['aviso', str(e)]
await _hacer()`);
  const [t, r] = sal.toJs(); if (t === 'aviso') throw new Error(r); return r;
}
onmessage = async ({ data }) => {
  try { const r = await segmentar(data), b = r.slice(); postMessage({ tipo: 'listo', archivo: b }, [b.buffer]); }
  catch (e) { console.error(e); postMessage({ tipo: 'error', texto: String(e?.message || e), memoria: /memory|device|buffer|alloc|lost/i.test(String(e?.message || e)) }); }
};
