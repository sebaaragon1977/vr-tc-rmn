// Lectura local de una serie DICOM (carpeta, archivos sueltos o .zip). Nada sale del dispositivo.
import { tick } from './volumen.js';
const CDN = 'https://cdn.jsdelivr.net/npm/';
const guion = src => new Promise((ok, mal) => { const s = document.createElement('script'); s.src = src; s.onload = ok; s.onerror = () => mal(new Error('No se pudo cargar el lector DICOM. Revisá la conexión.')); document.head.append(s); });
const CRUDO = ['1.2.840.10008.1.2', '1.2.840.10008.1.2.1'], SIN_PERDIDA = ['1.2.840.10008.1.2.4.57', '1.2.840.10008.1.2.4.70'];

async function* leer(archivos) {
  for (const f of archivos) {
    const n = f.name.toLowerCase();
    if (n.endsWith('.zip')) {
      if (!window.JSZip) await guion(CDN + 'jszip@3.10.1/dist/jszip.min.js');
      const z = await JSZip.loadAsync(await f.arrayBuffer());
      const l = Object.values(z.files).filter(x => !x.dir && !x.name.startsWith('__MACOSX'));
      for (let i = 0; i < l.length; i += 16) yield* await Promise.all(l.slice(i, i + 16).map(x => x.async('uint8array')));
    } else if (!/\.(txt|xml|jpe?g|png|pdf|html?|exe|inf|ini|dll|ds_store)$/.test(n) && n !== 'dicomdir') yield new Uint8Array(await f.arrayBuffer());
  }
}
const nums = (d, t) => (d.string(t) || '').split('\\').map(Number);

export async function leerDicom(archivos, { max = 40e6, avance = () => {} } = {}) {
  if (!window.dicomParser) await guion(CDN + 'dicom-parser@1.8.21/dist/dicomParser.min.js');
  const series = new Map(); let n = 0, comprimidos = 0, multi = 0, Dec = null;
  for await (const b of leer(archivos)) {
    if (++n % 15 === 0) { avance(`Leyendo archivos: ${n}`); await tick(); }
    let d; try { d = dicomParser.parseDicom(b); } catch { try { d = dicomParser.parseDicom(b, { TransferSyntaxUID: CRUDO[0] }); } catch { continue; } }
    const px = d.elements.x7fe00010; if (!px) continue;
    if (+(d.string('x00280008') || 1) > 1) { multi++; continue; }
    const filas = d.uint16('x00280010'), cols = d.uint16('x00280011'), bits = d.uint16('x00280100') || 16, N = filas * cols;
    const ipp = nums(d, 'x00200032'), iop = nums(d, 'x00200037'), ps = nums(d, 'x00280030');
    if (ipp.length < 3 || iop.length < 6 || !N || (d.uint16('x00280002') || 1) !== 1 || (bits !== 16 && bits !== 8)) continue;
    const ts = (d.string('x00020010') || CRUDO[0]).trim(); let raw;
    if (CRUDO.includes(ts)) raw = b.slice(px.dataOffset, px.dataOffset + N * bits / 8);
    else if (SIN_PERDIDA.includes(ts)) {
      Dec ||= (await import(CDN + 'jpeg-lossless-decoder-js@2.1.2/release/lossless.js')).Decoder;
      try { const fr = dicomParser.readEncapsulatedPixelDataFromFragments(d, px, 0, px.fragments.length); raw = new Uint8Array(new Dec().decompress(fr.buffer, fr.byteOffset, fr.length)).slice(0, N * bits / 8); } catch { comprimidos++; continue; }
    } else { comprimidos++; continue; }
    if (raw.length < N * bits / 8) continue;
    const pix = bits === 8 ? raw : d.uint16('x00280103') ? new Int16Array(raw.buffer) : new Uint16Array(raw.buffer);
    const clave = [d.string('x0020000e'), filas, cols, iop.map(v => v.toFixed(2)), d.string('x00180081') || '', d.string('x00080008') || ''].join('|');
    if (!series.has(clave)) series.set(clave, []);
    series.get(clave).push({ filas, cols, ipp, iop, ps, pix, a: +(d.string('x00281053') || 1) || 1, b: +(d.string('x00281052') || 0) || 0, mod: d.string('x00080060') || '', desc: d.string('x0008103e') || '' });
  }
  const S = [...series.values()].sort((a, b) => b.length - a.length)[0];
  if (!S || S.length < 12) throw new Error(comprimidos ? `El estudio está en un formato comprimido que todavía no leo (${comprimidos} imágenes). Exportalo como DICOM sin comprimir.` : multi ? 'El estudio viene en un solo archivo multicuadro, que todavía no leo. Exportalo como cortes sueltos.' : 'No encontré una serie DICOM con al menos 12 cortes.');

  avance('Ordenando los cortes'); await tick();
  const { iop, ps, filas, cols, mod } = S[0], u = iop.slice(0, 3), v = iop.slice(3, 6), w = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
  const pos = s => s.ipp[0] * w[0] + s.ipp[1] * w[1] + s.ipp[2] * w[2];
  S.sort((a, b) => pos(a) - pos(b));
  const T = S.filter((s, i) => !i || pos(s) - pos(S[i - 1]) > 0.01), saltos = T.slice(1).map((s, i) => pos(s) - pos(T[i])).sort((a, b) => a - b);
  const paso = saltos[saltos.length >> 1], total = pos(T.at(-1)) - pos(T[0]), nz = Math.round(total / paso) + 1;
  const faltan = saltos.some(s => s > paso * 1.5);

  const ct = mod === 'CT'; let lo = -1000, hi = 2200;
  if (!ct) { const m = []; for (const s of T) for (let i = 0; i < s.pix.length; i += 997) m.push(s.pix[i] * s.a + s.b); m.sort((a, b) => a - b); lo = m[0]; hi = m[Math.floor(m.length * 0.998)]; if (hi <= lo) hi = lo + 1; }
  // reducción en el plano mientras se arma, para no llenar la memoria del visor
  let f = 1; while ((cols / f | 0) * (filas / f | 0) * nz > max * 1.6 && f < 4) f++;
  const X = cols / f | 0, Y = filas / f | 0, q = new Uint8Array(X * Y * nz), esc = 255 / (hi - lo) / (f * f); let k0 = 0;
  for (let k = 0; k < nz; k++) {
    if (k % 20 === 0) { avance(`Armando el volumen ${Math.round(k / nz * 100)} %`); await tick(); }
    const z = pos(T[0]) + k * paso; while (k0 < T.length - 1 && Math.abs(pos(T[k0 + 1]) - z) <= Math.abs(pos(T[k0]) - z)) k0++;
    const s = T[k0]; let o = k * X * Y;
    for (let j = 0; j < Y; j++) for (let i = 0; i < X; i++) {
      let t = 0; for (let b = 0; b < f; b++) for (let a = 0; a < f; a++) t += s.pix[(j * f + b) * cols + i * f + a];
      const r = (t * s.a + (s.b - lo) * f * f) * esc; q[o++] = r < 0 ? 0 : r > 255 ? 255 : r;
    }
  }
  const O = T[0].ipp, h = (f - 1) / 2, D = [0, 1, 2].map(r => (T.at(-1).ipp[r] - O[r]) / (nz - 1));   // incluye la inclinación del gantry
  const matriz = [0, 1, 2].flatMap(r => [u[r] * ps[1] * f, v[r] * ps[0] * f, D[r], O[r] + h * (u[r] * ps[1] + v[r] * ps[0])]);
  return { id: 'propio', nombre: ct ? 'TC propia' : mod === 'MR' ? 'RMN propia' : 'Estudio propio', modalidad: ct ? 'CT' : 'MR', detalle: `${T.length} cortes de ${paso.toFixed(2).replace('.', ',')} mm${faltan ? '. Atención: faltan cortes o la separación no es pareja' : ''}`, aviso: faltan, dims: [X, Y, nz], matriz, lo, hi, q };
}
