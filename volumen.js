// Del estudio crudo (voxeles + matriz ijk→LPS en mm) a las texturas que usa el visor.
// Canal R: intensidad (0–255 entre lo y hi). Canal G: etiqueta (0 exterior, 128 cuerpo, 255 aire interno).
// El canal G es el lugar previsto para la segmentación.
export const tick = () => new Promise(r => setTimeout(r, 0));

// Reduce por promedio de bloques enteros hasta entrar en `max` voxeles.
function reducir(e, max) {
  let { q, dims: [nx, ny, nz], matriz: m } = e;
  const paso = [0, 1, 2].map(c => Math.hypot(m[c], m[4 + c], m[8 + c])), f = [1, 1, 1], n = [nx, ny, nz];
  while (n.reduce((a, d, i) => a * Math.floor(d / f[i]), 1) > max) {
    let k = 0; for (let i = 1; i < 3; i++) if (paso[i] * f[i] < paso[k] * f[k] * 0.999) k = i;
    f[k]++;
  }
  if (f[0] * f[1] * f[2] === 1) return e;
  const [X, Y, Z] = n.map((d, i) => Math.floor(d / f[i])), out = new Uint8Array(X * Y * Z), N = f[0] * f[1] * f[2];
  let o = 0;
  for (let k = 0; k < Z; k++) for (let j = 0; j < Y; j++) for (let i = 0; i < X; i++) {
    let s = 0;
    for (let c = 0; c < f[2]; c++) for (let b = 0; b < f[1]; b++) {
      let p = i * f[0] + nx * (j * f[1] + b + ny * (k * f[2] + c));
      for (let a = 0; a < f[0]; a++) s += q[p++];
    }
    out[o++] = s / N;
  }
  const M = m.slice();
  for (let r = 0; r < 3; r++) {
    M[r * 4 + 3] += [0, 1, 2].reduce((a, c) => a + m[r * 4 + c] * (f[c] - 1) / 2, 0);
    for (let c = 0; c < 3; c++) M[r * 4 + c] = m[r * 4 + c] * f[c];
  }
  return { ...e, q: out, dims: [X, Y, Z], matriz: M };
}

function dilatar(a, [x, y, z], veces) {
  for (let v = 0; v < veces; v++) {
    const b = a.slice(); let p = 0;
    for (let k = 0; k < z; k++) for (let j = 0; j < y; j++) for (let i = 0; i < x; i++, p++) if (b[p]) {
      if (i) a[p - 1] = 1; if (i < x - 1) a[p + 1] = 1;
      if (j) a[p - x] = 1; if (j < y - 1) a[p + x] = 1;
      if (k) a[p - x * y] = 1; if (k < z - 1) a[p + x * y] = 1;
    }
  }
  return a;
}

export async function prepararVolumen(estudio, { max = 40e6, avance = () => {} } = {}) {
  avance('Ajustando la resolución'); await tick();
  const e = reducir(estudio, max);
  let { q, dims: [nx, ny, nz], matriz: m, lo, hi, modalidad } = e;
  const mm = [0, 1, 2].map(c => Math.hypot(m[c], m[4 + c], m[8 + c]));
  const piel = modalidad === 'CT' ? umbralTC(q, lo, hi) : umbralRM(q);

  // --- Máscara gruesa (~3 mm): qué es cuerpo y qué es exterior ---
  avance('Separando el cuerpo del fondo'); await tick();
  const f = mm.map(s => Math.max(1, Math.round(3 / s))), C = [nx, ny, nz].map((n, i) => Math.ceil(n / f[i])), [cx, cy, cz] = C, nc = cx * cy * cz;
  const S = new Uint8Array(nc), Smax = new Uint8Array(nc);                // S: centro de la celda; Smax: algún voxel con tejido
  for (let k = 0, p = 0; k < cz; k++) for (let j = 0; j < cy; j++) for (let i = 0; i < cx; i++, p++) {
    const a = Math.min(nx - 1, i * f[0] + (f[0] >> 1)), b = Math.min(ny - 1, j * f[1] + (f[1] >> 1)), c = Math.min(nz - 1, k * f[2] + (f[2] >> 1));
    S[p] = q[a + nx * (b + ny * c)] >= piel ? 1 : 0;
    const a1 = Math.min(nx, (i + 1) * f[0]), b1 = Math.min(ny, (j + 1) * f[1]), c1 = Math.min(nz, (k + 1) * f[2]);
    if (S[p]) Smax[p] = 1; else fuera: for (let w = k * f[2]; w < c1; w++) for (let v = j * f[1]; v < b1; v++) for (let u = i * f[0]; u < a1; u++) if (q[u + nx * (v + ny * w)] >= piel) { Smax[p] = 1; break fuera; }
  }
  // erosión de 2 celdas y componente más grande: descarta camilla y apoyacabezas
  const inv = S.map(v => v ? 0 : 1); const rm = modalidad !== 'CT'; dilatar(inv, C, rm ? 1 : 2);
  const lab = new Int32Array(nc), pila = new Int32Array(nc); let mejor = 0, tam = 0, id = 0;
  for (let s = 0; s < nc; s++) if (!inv[s] && !lab[s]) {
    let n = 0, t = 1; pila[0] = s; lab[s] = ++id;
    while (t) {
      const p = pila[--t]; n++;
      const i = p % cx, j = (p / cx | 0) % cy, k = p / (cx * cy) | 0;
      const ver = r => { if (!inv[r] && !lab[r]) { lab[r] = id; pila[t++] = r; } };
      if (i) ver(p - 1); if (i < cx - 1) ver(p + 1); if (j) ver(p - cx); if (j < cy - 1) ver(p + cx); if (k) ver(p - cx * cy); if (k < cz - 1) ver(p + cx * cy);
    }
    if (n > tam) { tam = n; mejor = id; }
  }
  if (!tam) throw new Error('No encontré tejido en el estudio.');
  const cuerpo = new Uint8Array(nc); for (let p = 0; p < nc; p++) cuerpo[p] = lab[p] === mejor ? 1 : 0;
  for (let v = 0; v < 20; v++) { dilatar(cuerpo, C, 1); for (let p = 0; p < nc; p++) cuerpo[p] &= Smax[p]; }
  // exterior = lo que se ve desde afuera en línea recta (menos desde abajo, por donde entra la vía aérea)
  const ext = new Uint8Array(nc), st = [1, cx, cx * cy];
  const inferior = [0, 1, 2].map(c => m[8 + c] / mm[c]);
  // una cara cortada por el campo del estudio (llena de cuerpo) tampoco es exterior
  const capa = (a, n) => { let t = 0; const u = (a + 1) % 3, v = (a + 2) % 3; for (let i = 0; i < C[u]; i++) for (let j = 0; j < C[v]; j++) t += cuerpo[i * st[u] + j * st[v] + n * st[a]]; return t; };
  const libres = [];
  for (let a = 0; a < 3; a++) {
    const u = (a + 1) % 3, v = (a + 2) % 3;
    for (const signo of [1, -1]) {
      if (signo * inferior[a] > 0.7) continue;           // rayo que sube desde los pies
      const h = Math.min(6, C[a] >> 2); if (!rm && capa(a, signo > 0 ? h : C[a] - 1 - h) > .7 * capa(a, C[a] >> 1)) continue;
      libres.push([a, signo]);
      for (let i = 0; i < C[u]; i++) for (let j = 0; j < C[v]; j++) {
        let p = i * st[u] + j * st[v] + (signo > 0 ? 0 : (C[a] - 1) * st[a]);
        for (let n = 0; n < C[a] && !cuerpo[p]; n++, p += signo * st[a]) ext[p] = n < 4 || ext[p] === 2 ? 2 : 1;   // 2: pegado al borde del estudio
      }
    }
  }
  // saca rayos sueltos que se colaron por aberturas angostas (narinas)
  const noExt = dilatar(ext.map(v => v ? 0 : 1), C, 1); for (let p = 0; p < nc; p++) ext[p] = noExt[p] && ext[p] !== 2 ? 0 : 1;
  for (let v = 0; v < 3; v++) { dilatar(ext, C, 1); for (let p = 0; p < nc; p++) if (S[p]) ext[p] = 0; }   // sin atravesar tejido
  dilatar(ext, C, 1); for (const [a, signo] of libres) { const u = (a + 1) % 3, v = (a + 2) % 3; for (let i = 0; i < C[u]; i++) for (let j = 0; j < C[v]; j++) ext[i * st[u] + j * st[v] + (signo > 0 ? 0 : (C[a] - 1) * st[a])] = 1; }
  const cerca = dilatar(cuerpo.slice(), C, rm ? 5 : 2);

  // --- Recorte al cuerpo ---
  const mn = [cx, cy, cz], mx = [0, 0, 0];
  for (let k = 0, p = 0; k < cz; k++) for (let j = 0; j < cy; j++) for (let i = 0; i < cx; i++, p++) if (cuerpo[p]) {
    const t = [i, j, k]; for (let a = 0; a < 3; a++) { if (t[a] < mn[a]) mn[a] = t[a]; if (t[a] > mx[a]) mx[a] = t[a]; }
  }
  const N = [nx, ny, nz], ini = mn.map((v, a) => Math.max(0, (v - 1) * f[a])), fin = mx.map((v, a) => Math.min(N[a], (v + 2) * f[a]));
  const [X, Y, Z] = fin.map((v, a) => v - ini[a]);

  // --- Textura final + bloques para saltear espacio vacío ---
  const cpu = modalidad === 'CT' ? new Uint8Array(X * Y * Z) : null, rg = new Uint8Array(X * Y * Z * 2), B = 8, bl = [X, Y, Z].map(n => Math.ceil(n / B)), bq = new Uint8Array(bl[0] * bl[1] * bl[2] * 2);
  const ct = modalidad === 'CT', banda = Math.max(4, Math.round(250 / (hi - lo) * 255));
  const cel = Array.from({ length: X }, (_, i) => ((i + ini[0]) / f[0]) | 0);
  let o = 0;
  for (let k = 0; k < Z; k++) {
    if (k % 24 === 0) { avance(`Preparando el volumen ${Math.round(k / Z * 100)} %`); await tick(); }
    const ck = ((k + ini[2]) / f[2] | 0) * cx * cy;
    for (let j = 0; j < Y; j++) {
      const c0 = ck + ((j + ini[1]) / f[1] | 0) * cx; let p = ini[0] + nx * (j + ini[1] + ny * (k + ini[2]));
      const b0 = (j >> 3) * bl[0] + (k >> 3) * bl[0] * bl[1];
      for (let i = 0; i < X; i++, p++, o += 2) {
        const c = c0 + cel[i]; let v = q[p], g = 128;
        if (!cerca[c]) { v = 0; g = 0; }
        else if (v < piel) {
          if (ext[c]) g = 0;
          else if (ct) g = 128 + 127 * Math.min(1, (piel - v) / banda);
        }
        rg[o] = v; rg[o + 1] = g; if (cpu) cpu[o >> 1] = g ? Math.max(1, v) : 0;
        const b = (b0 + (i >> 3)) * 2; if (v > bq[b]) bq[b] = v; if (g > bq[b + 1]) bq[b + 1] = g;
      }
    }
  }
  // borde de un voxel: la interpolación lineal mira el bloque vecino
  const bq2 = bq.slice();
  for (let k = 0; k < bl[2]; k++) for (let j = 0; j < bl[1]; j++) for (let i = 0; i < bl[0]; i++) {
    const p = (i + bl[0] * (j + bl[1] * k)) * 2;
    for (let c = -1; c <= 1; c++) for (let b = -1; b <= 1; b++) for (let a = -1; a <= 1; a++) {
      const I = i + a, J = j + b, K = k + c; if (I < 0 || J < 0 || K < 0 || I >= bl[0] || J >= bl[1] || K >= bl[2]) continue;
      const r = (I + bl[0] * (J + bl[1] * K)) * 2; if (bq[r] > bq2[p]) bq2[p] = bq[r]; if (bq[r + 1] > bq2[p + 1]) bq2[p + 1] = bq[r + 1];
    }
  }
  const M = m.slice(); for (let r = 0; r < 3; r++) M[r * 4 + 3] += [0, 1, 2].reduce((a, c) => a + m[r * 4 + c] * ini[c], 0);
  return { ...e, q: null, rg, cpu, dims: [X, Y, Z], bloques: bq2, dimsBloques: bl, matriz: M, mm, piel };
}

// Umbral aire/tejido en TC: a mitad de camino entre el aire y el pico de partes blandas.
// En cone beam las UH no están calibradas, por eso no alcanza con un valor fijo.
function umbralTC(q, lo, hi) {
  const h = new Float64Array(256), b = u => Math.max(0, Math.min(255, Math.round((u - lo) / (hi - lo) * 255))); for (let i = 0; i < q.length; i += 7) h[q[i]]++;
  let pico = b(0), m = -1; for (let i = b(-500); i <= b(250); i++) if (h[i] > m) { m = h[i]; pico = i; }
  return Math.max(4, Math.round(b(-1000) + .6 * (pico - b(-1000))));
}

// Umbral aire/tejido en RMN: Otsu sobre la mitad baja del histograma
function umbralRM(q) {
  const h = new Float64Array(128); for (let i = 0; i < q.length; i += 7) if (q[i] < 128) h[q[i]]++;
  let tot = 0, sum = 0; for (let i = 0; i < 128; i++) { tot += h[i]; sum += i * h[i]; }
  let w = 0, s = 0, best = 0, u = 20;
  for (let i = 0; i < 128; i++) { w += h[i]; if (!w || w === tot) continue; s += i * h[i]; const d = s / w - (sum - s) / (tot - w), v = w * (tot - w) * d * d; if (v > best) { best = v; u = i; } }
  return Math.max(10, Math.min(60, Math.round(u * 0.8)));
}
