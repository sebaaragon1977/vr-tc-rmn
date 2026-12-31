// Trabajador de la cirugía virtual: abre celdas en el bloque del receso y vuelve a buscar el camino del drenaje y su calibre.
// Repite el cálculo de segmentacion/nucleo.py y via.py. En el bloque, 0 a 254 es densidad ((UH + 1000) / 6) y 255 es lo que no se abre ni se atraviesa.
const AIRE = (1000 - 450) / 6, PARED = 2.6;                                  // mm de pared que se resecan entre dos espacios abiertos
let B = {};                                                                  // por lado: { D, H, E, esp, inicio, salida, fin }

function distancia(M, [X, Y, Z]) {                                            // distancia euclidiana al cuadrado, en vóxeles, hasta M
  const INF = 1e9, d = new Float32Array(X * Y * Z), n = Math.max(X, Y, Z), f = new Float64Array(n), v = new Int32Array(n), z = new Float64Array(n + 1);
  for (let i = 0; i < d.length; i++) d[i] = M[i] ? 0 : INF;
  const linea = (o, paso, m) => {
    for (let i = 0; i < m; i++) f[i] = d[o + i * paso]; let k = 0; v[0] = 0; z[0] = -INF; z[1] = INF;
    for (let q = 1; q < m; q++) { let s; do { const r = v[k]; s = (f[q] + q * q - f[r] - r * r) / (2 * q - 2 * r); } while (s <= z[k] && --k > -1); k++; v[k] = q; z[k] = s; z[k + 1] = INF; }
    k = 0; for (let q = 0; q < m; q++) { while (z[k + 1] < q) k++; d[o + q * paso] = (q - v[k]) ** 2 + f[v[k]]; }
  };
  for (let c = 0; c < Z; c++) for (let b = 0; b < Y; b++) linea(X * (b + Y * c), 1, X);
  for (let c = 0; c < Z; c++) for (let a = 0; a < X; a++) linea(a + X * Y * c, X, Y);
  for (let b = 0; b < Y; b++) for (let a = 0; a < X; a++) linea(a + X * b, X * Y, Z);
  return d;
}

// Abre: vacía cada celda y reseca la pared que comparte con la luz del drenaje o con otra celda abierta
function abrir(b, ids, luz) {
  const { D, H, E, esp } = b, n = H.length, S = H.slice(), hueco = []; if (!ids.length) return { S, hueco }; const lim = (PARED / esp) ** 2, comun = new Uint8Array(n), ab = new Set(ids), libre = new Set(luz);
  for (let i = 0; i < n; i++) comun[i] = H[i] < AIRE && (E[i] === 0 || libre.has(E[i])) ? 1 : 0;
  const dc = distancia(comun, D), dist = ids.map(id => distancia(E.map(e => e === id ? 1 : 0), D));
  for (let i = 0; i < n; i++) {
    if (H[i] === 255) continue; let k = 0; for (const d of dist) if (d[i] <= lim) k++;
    if (ab.has(E[i]) || k && (k > 1 || dc[i] <= lim) && H[i] >= AIRE && (E[i] === 0 || libre.has(E[i]))) { S[i] = 0; hueco.push(i); }
  }
  return { S, hueco };
}

function camino(S, [X, Y, Z], esp, ini, fin) {
  const n = S.length, noAire = new Uint8Array(n); for (let i = 0; i < n; i++) noAire[i] = S[i] < 500 / 6 ? 0 : 1; const dA = distancia(noAire, [X, Y, Z]), C = new Float32Array(n);
  for (let i = 0; i < n; i++) { const h = S[i] * 6 - 1000; C[i] = S[i] === 255 ? Infinity : 1 + 40 * Math.min(3, Math.max(0, (h + 930) / 700)) ** 1.5 + 3 / (Math.sqrt(dA[i]) + .5) + (h > -250 ? 200 : 0); }
  const idx = p => p[0] + X * (p[1] + Y * p[2]), a = idx(ini), z = idx(fin), T = new Float32Array(n).fill(Infinity), de = new Int32Array(n).fill(-1), V = []; if (!isFinite(C[a])) C[a] = 50; if (!isFinite(C[z])) C[z] = 50;
  for (let c = -1; c < 2; c++) for (let b = -1; b < 2; b++) for (let e = -1; e < 2; e++) if (e || b || c) V.push([e, b, c, e + X * (b + Y * c), Math.hypot(e, b, c) / 2]);
  const K = [], I = []; const meter = (k, i) => { let j = K.length; K.push(k); I.push(i); while (j) { const p = (j - 1) >> 1; if (K[p] <= k) break; K[j] = K[p]; I[j] = I[p]; j = p; } K[j] = k; I[j] = i; };
  const sacar = () => { const k = K[0], i = I[0], uk = K.pop(), ui = I.pop(), m = K.length; if (m) { let j = 0; for (;;) { let h = 2 * j + 1; if (h >= m) break; if (h + 1 < m && K[h + 1] < K[h]) h++; if (K[h] >= uk) break; K[j] = K[h]; I[j] = I[h]; j = h; } K[j] = uk; I[j] = ui; } return [k, i]; };
  T[a] = 0; meter(0, a);
  while (K.length) {
    const [t, i] = sacar(); if (t > T[i]) continue; if (i === z) break; const x = i % X, y = (i / X | 0) % Y, w = i / (X * Y) | 0;
    for (const [e, b, c, o, l] of V) { const p = x + e, q = y + b, r = w + c; if (p < 0 || q < 0 || r < 0 || p >= X || q >= Y || r >= Z) continue; const j = i + o, s = t + (C[i] + C[j]) * l; if (s < T[j]) { T[j] = s; de[j] = i; meter(s, j); } }
  }
  if (!isFinite(T[z])) return null; const P = []; for (let i = z; i >= 0; i = de[i]) P.push([i % X, (i / X | 0) % Y, i / (X * Y) | 0]); return P.reverse();
}

function suavizar(P, s = 2) {
  const r = Math.ceil(4 * s), n = P.length, k = Array.from({ length: 2 * r + 1 }, (_, i) => Math.exp(-((i - r) ** 2) / (2 * s * s))), t = k.reduce((a, b) => a + b);
  return P.map((p, i) => i && i < n - 1 ? [0, 1, 2].map(e => k.reduce((a, w, j) => a + w * P[Math.min(n - 1, Math.max(0, i + j - r))][e], 0) / t) : p.slice());
}

function calibre(S, [X, Y, Z], esp, P) {
  const R = 6, paso = .3, m = Math.round(R / paso), N = 2 * m + 1, val = (x, y, z) => {
    x = Math.min(X - 1.001, Math.max(0, x)); y = Math.min(Y - 1.001, Math.max(0, y)); z = Math.min(Z - 1.001, Math.max(0, z)); const a = x | 0, b = y | 0, c = z | 0, u = x - a, v = y - b, w = z - c, i = a + X * (b + Y * c), f = X, g = X * Y;
    return (1 - w) * ((1 - v) * ((1 - u) * S[i] + u * S[i + 1]) + v * ((1 - u) * S[i + f] + u * S[i + f + 1])) + w * ((1 - v) * ((1 - u) * S[i + g] + u * S[i + g + 1]) + v * ((1 - u) * S[i + g + f] + u * S[i + g + f + 1]));
  }, Q = suavizar(P, 1.5 / esp), eje = i => { const a = Q[Math.max(0, i - 1)], b = Q[Math.min(Q.length - 1, i + 1)], d = [0, 1, 2].map(e => b[e] - a[e]), l = Math.hypot(...d) || 1; return d.map(x => x / l); };
  const cruz = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  return P.map((p, i) => {
    const d = eje(i); let a = cruz(d, Math.abs(d[2]) < .9 ? [0, 0, 1] : [1, 0, 0]); const l = Math.hypot(...a); a = a.map(x => x / l); const b = cruz(d, a), A = new Uint8Array(N * N);
    for (let u = 0; u < N; u++) for (let v = 0; v < N; v++) { const s = (u - m) * paso / esp, t = (v - m) * paso / esp; A[u * N + v] = val(p[0] + s * a[0] + t * b[0], p[1] + s * a[1] + t * b[1], p[2] + s * a[2] + t * b[2]) < AIRE ? 1 : 0; }
    let ini = -1, mejor = 1; for (let u = 0; u < N; u++) for (let v = 0; v < N; v++) if (A[u * N + v]) { const r = Math.hypot(u - m, v - m) * paso; if (r < mejor) { mejor = r; ini = u * N + v; } } if (ini < 0) return { mm: 0, eje: d };
    const L = new Uint8Array(N * N), pila = [ini]; L[ini] = 1; while (pila.length) { const j = pila.pop(), u = j / N | 0, v = j % N; for (const [x, y] of [[1, 0], [-1, 0], [0, 1], [0, -1]]) { const p = u + x, q = v + y; if (p >= 0 && q >= 0 && p < N && q < N && A[p * N + q] && !L[p * N + q]) { L[p * N + q] = 1; pila.push(p * N + q); } } }
    const F = []; for (let u = -1; u <= N; u++) for (let v = -1; v <= N; v++) if (u < 0 || v < 0 || u >= N || v >= N ? true : !L[u * N + v]) { let borde = false; for (const [x, y] of [[1, 0], [-1, 0], [0, 1], [0, -1]]) { const p = u + x, q = v + y; if (p >= 0 && q >= 0 && p < N && q < N && L[p * N + q]) borde = true; } if (borde) F.push([u, v]); }
    let g = 0; for (let u = 0; u < N; u++) for (let v = 0; v < N; v++) if (L[u * N + v] && Math.hypot(u - m, v - m) * paso < 3) { let r = 1e9; for (const [p, q] of F) { const h = (p - u) ** 2 + (q - v) ** 2; if (h < r) { r = h; if (r <= g) break; } } if (r > g) g = r; }
    return { mm: 2 * Math.sqrt(g) * paso, eje: d };
  });
}

function operar(lado, ids, luz, conHueco) {
  const b = B[lado], { S, hueco } = abrir(b, ids, luz), P = camino(S, b.D, b.esp, b.inicio, b.fin); if (!P) return null;
  const Q = suavizar(P), sale = Math.max(0, Q.findIndex(q => q[2] <= b.salida[2])), R = Q.slice(sale), c = calibre(S, b.D, b.esp, R); let s = 0, util = -1, sin = 0; const g = c.map((x, i) => [c[Math.max(0, i - 1)].mm, x.mm, c[Math.min(c.length - 1, i + 1)].mm].sort((a, b) => a - b)[1]), zf = R.at(-1)[2], zi = R[0][2]; const largo = [0];
  for (let i = 1; i < R.length; i++) largo.push(s += Math.hypot(...[0, 1, 2].map(e => R[i][e] - R[i - 1][e])) * b.esp);
  for (let i = 0; i < R.length; i++) { if (largo[i] <= 1 || R[i][2] <= zf + .3 * (zi - zf)) continue; if (!g[i]) { sin += b.esp; continue; } if (util < 0 || g[i] < g[util]) util = i; }
  return { puntos: Q, mm: util < 0 ? 0 : +g[util].toFixed(1), punto: util < 0 ? null : R[util], eje: util < 0 ? null : c[util].eje, a_mm: util < 0 ? 0 : +largo[util].toFixed(1), sin: sin >= .6, hueco: conHueco ? hueco : null };
}

self.onmessage = ({ data: m }) => {
  try {
    if (m.bloques) { B = m.bloques; return; }
    if (m.comparar) return self.postMessage({ id: m.id, tabla: m.comparar.map(ids => { const r = operar(m.lado, ids, m.luz); return r && { mm: r.mm, sin: r.sin }; }) });
    self.postMessage({ id: m.id, r: operar(m.lado, m.ids, m.luz, true) });
  } catch (e) { self.postMessage({ id: m.id, error: String(e.message || e) }); }
};
