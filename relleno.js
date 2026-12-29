// Trabajador: cierra huecos en láminas óseas finas, en dos pasos.
// 1) Láminas tenues: desde el hueso, avanza hasta `mm` por voxeles que no llegan al umbral pero son más densos
//    que las partes blandas y que lo que tienen a los dos lados (hueso fino borroneado por el grosor del corte).
// 2) Huecos: un voxel que no llega al umbral se rellena si tiene hueso a ambos lados, a menos de `mm`, en varias direcciones
//    (como un agujero en una lámina). Límite conocido: también cierra orificios reales y rendijas entre paredes más chicos que `mm`.
let v, X, Y, Z, esp, piel;                                                 // v: 0 = fuera del cuerpo
const DIR = []; for (let c = -1; c <= 1; c++) for (let b = -1; b <= 1; b++) for (let a = -1; a <= 1; a++) if (c > 0 || (c === 0 && (b > 0 || (b === 0 && a > 0)))) DIR.push([a, b, c]);

export function rellenar({ v, X, Y, Z, esp, piel }, { hueso, mm, respetarAire }) {
  const N = X * Y * Z, XY = X * Y, F = new Uint8Array(N), min = respetarAire ? Math.min(piel, hueso) : 1; let total = 0;
  if (mm > 0) {
    const n = new Uint8Array(N);
    // paso 1
    const H = new Uint8Array(N); for (let p = 0; p < N; p++) if (v[p] > hueso) H[p] = 1;
    const blando = piel / .6; let r1 = 0, r2 = 1;                           // ruido: diferencia entre vecinos en partes blandas
    for (let p = 3 * XY; p < N - 3 * XY; p += 101) if (Math.abs(v[p] - blando) < 12 && Math.abs(v[p + 3] - blando) < 12) { r1 += Math.abs(v[p] - v[p + 3]); r2++; }
    const tenue = Math.max(piel + 1, blando + .5 * (hueso - blando)), contraste = Math.max(12, 4 * r1 / r2), menor = Math.min(...esp);
    const lados = DIR.map(([a, b, c]) => { const h = Math.max(1, Math.round(1.8 / Math.hypot(a * esp[0], b * esp[1], c * esp[2]))); return [a * h, b * h, c * h, (a + b * X + c * XY) * h]; });
    const lamina = p => {
      const i = p % X, j = (p / X | 0) % Y, k = p / XY | 0, w = v[p] - contraste;
      for (const [a, b, c, s] of lados) if (i + a >= 0 && i + a < X && i - a >= 0 && i - a < X && j + b >= 0 && j + b < Y && j - b >= 0 && j - b < Y && k + c < Z && k - c >= 0 && v[p + s] <= w && v[p - s] <= w) return true;
      return false;
    };
    let frente = []; const seis = [1, -1, X, -X, XY, -XY];
    for (let p = XY; p < N - XY; p++) if (H[p]) for (const s of seis) { const q = p + s; if (!H[q] && v[q] >= tenue) { H[q] = lamina(q) ? 2 : 3; if (H[q] === 2) frente.push(q); } }
    for (let d = menor; d < mm && frente.length; d += menor) {
      const sig = []; for (const p of frente) if (p > XY && p < N - XY) for (const s of seis) { const q = p + s; if (!H[q] && v[q] >= tenue) { H[q] = lamina(q) ? 2 : 3; if (H[q] === 2) sig.push(q); } }
      frente = sig;
    }
    for (let p = 0; p < N; p++) if (H[p] === 3) H[p] = 0;
    // paso 2
    const pas = DIR.map(([a, b, c]) => ({ a, b, c, s: a + b * X + c * XY, m: Math.floor(mm / Math.hypot(a * esp[0], b * esp[1], c * esp[2])) }));
    for (let k = 0, p = 0; k < Z; k++) for (let j = 0; j < Y; j++) for (let i = 0; i < X; i++, p++) {
      if (!H[p]) continue;
      for (const { a, b, c, s, m } of pas) {
        // cuántos pasos entran antes de salir del volumen
        let t = Math.min(m + 1, a > 0 ? X - 1 - i : a < 0 ? i : 1e9, b > 0 ? Y - 1 - j : b < 0 ? j : 1e9, c > 0 ? Z - 1 - k : 1e9);
        if (t < 2 || H[p + s]) continue;
        let q = p + s, d = 1; while (d < t && !H[q]) { q += s; d++; }
        if (H[q]) for (let r = p + s; r !== q; r += s) n[r]++;
      }
    }
    // relleno + suavizado: el hueso vecino cuenta para que la unión no deje escalón
    const lleno = p => H[p] > 0 || (n[p] >= 3 && v[p] >= min && n[p] <= 8);
    const K = []; for (let c = -1; c <= 1; c++) for (let b = -1; b <= 1; b++) for (let a = -1; a <= 1; a++) K.push([a + b * X + c * XY, (2 - Math.abs(a)) * (2 - Math.abs(b)) * (2 - Math.abs(c)) * 4 - 0.01]);
    for (let k = 1; k < Z - 1; k++) for (let j = 1; j < Y - 1; j++) for (let i = 1, p = 1 + j * X + k * XY; i < X - 1; i++, p++) {
      if (H[p] === 1 || !lleno(p)) continue; total++;
      for (const [o] of K) { const q = p + o; if (F[q]) continue; let s = 0; for (const [u, w] of K) { const r = q + u; if (r >= 0 && r < N && lleno(r)) s += w; } F[q] = Math.max(1, Math.min(255, s)); }
    }
  }
  const B = 8, bx = Math.ceil(X / B), by = Math.ceil(Y / B), bz = Math.ceil(Z / B), bloques = new Uint8Array(bx * by * bz);
  if (total) for (let k = 0, p = 0; k < Z; k++) for (let j = 0; j < Y; j++) { const b0 = bx * ((j >> 3) + by * (k >> 3)); for (let i = 0; i < X; i++, p++) if (F[p]) bloques[b0 + (i >> 3)] = 1; }
  return { F, bloques, total };
}
if (typeof self !== 'undefined' && typeof window === 'undefined' && self.postMessage) self.onmessage = ({ data: d }) => {
  if (d.v) { ({ v, X, Y, Z, esp, piel } = d); return; }
  const r = rellenar({ v, X, Y, Z, esp, piel }, d); self.postMessage({ id: d.id, ...r }, [r.F.buffer, r.bloques.buffer]);
};
