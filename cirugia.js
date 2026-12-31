// Cirugía virtual: elegir qué celdas abrir, ver el drenaje nuevo y comparar aperturas. El cálculo corre en cirugia-calculo.js.
const LADO = { der: 'derecho', izq: 'izquierdo' }, mm = v => String(v).replace('.', ',') + ' mm';
const el = (t, texto, clase) => { const e = document.createElement(t); if (texto) e.textContent = texto; if (clase) e.className = clase; return e; };
const corto = e => e.nombre.replace(/, lado .*$/, '');

export function iniciarCirugia(A, caja) {
  const seg = A.seg; let obrero = null, pedido = 0, cab = null; const espera = new Map(), cir = A.cirugia = { tocar: false, lados: {}, hay: () => !!cab };
  const pedir = m => new Promise((ok, mal) => { const id = ++pedido; espera.set(id, { ok, mal }); obrero.postMessage({ id, ...m }); });
  const lps = (k, p) => { const m = cab.cirugia[k].matriz; return [0, 1, 2].map(r => m[r * 4] * p[0] + m[r * 4 + 1] * p[1] + m[r * 4 + 2] * p[2] + m[r * 4 + 3]); };
  cir.quitar = () => { obrero?.terminate(); obrero = null; cab = null; espera.clear(); cir.lados = {}; cir.tocar = false; caja.hidden = true; caja.replaceChildren(); };
  cir.poner = s => {
    cir.quitar(); if (!s) return; caja.hidden = false; caja.append(el('h3', 'Cirugía virtual'));
    if (!s.cirugia || !Object.keys(s.cirugia).length) { caja.append(el('p', s.cirugia ? 'No se pudo calcular el drenaje de ningún lado, así que no hay cirugía virtual para este estudio.' : s.tumor && !s.previo ? 'Tocá Volver a segmentar para usar la cirugía virtual.' : 'Esta segmentación es de una versión anterior. Volvé a segmentar para usar la cirugía virtual.', 'nota')); return; }
    cab = s; obrero = new Worker(new URL('./cirugia-calculo.js', import.meta.url));
    obrero.onmessage = ({ data: d }) => { const e = espera.get(d.id); espera.delete(d.id); if (e) d.error ? e.mal(new Error(d.error)) : e.ok(d); };
    obrero.onerror = e => { console.error(e); for (const x of espera.values()) x.mal(new Error('falló el cálculo')); espera.clear(); };
    const { dims: [GX, GY, GZ], datos } = (s.previo || s).etiquetas, G = new Uint8Array(s.datos, s.base + datos[0], datos[1]), bloques = {};
    for (const [k, c] of Object.entries(s.cirugia)) {
      const [X, Y, Z] = c.dims, E = new Uint8Array(X * Y * Z), a = s.previo ? s.previo.desde[k] : c.desde;   // si hay un tumor marcado, usa las etiquetas de antes
      for (let z = 0; z < Z; z++) for (let y = 0; y < Y; y++) for (let x = 0; x < X; x++) { const p = x + a[0], q = y + a[1], r = z + a[2]; if (p >= 0 && q >= 0 && r >= 0 && p < GX && q < GY && r < GZ) E[x + X * (y + Y * z)] = G[p + GX * (q + GY * r)]; }
      bloques[k] = { D: c.dims, H: new Uint8Array(s.datos, s.base + c.datos[0], c.datos[1]).slice(), E, esp: s.esp, inicio: c.inicio, salida: c.salida, fin: c.fin };
      const del = r => s.estructuras.filter(e => e.clave.endsWith('_' + k) && r.test(e.clave));
      cir.lados[k] = { celdas: del(/^(celda|etmoides_ant)/), luz: del(/^(drenaje|frontal)/).map(e => e.id), abiertas: new Set(), antes: null, ahora: null, tabla: null, original: { ...seg.vias[k] } };
    }
    obrero.postMessage({ bloques }); armar();
    for (const k of Object.keys(cir.lados)) operar(k);
  };
  let turno = 0;
  async function operar(k) {
    const L = cir.lados[k], de = cab, ids = L.celdas.filter(e => L.abiertas.has(e.clave)).map(e => e.id), t = L.turno = ++turno; L.calculando = true; A.pintar();
    try {
      const { r } = await pedir({ lado: k, ids, luz: L.luz }); if (cab !== de) return; if (!ids.length && r) L.antes = r; if (L.turno !== t) return; L.calculando = false; L.error = !r; if (!r) return A.pintar(); if (!ids.length) L.antes = r; L.ahora = r;
      if (ids.length) seg.vias[k] = { puntos: r.puntos.map(p => lps(k, p)), antes: L.original.puntos, dudoso: r.sin, mm: r.mm, punto: r.punto && lps(k, r.punto), eje: r.eje && (o => { const v = lps(k, r.eje).map((x, i) => x - o[i]), n = Math.hypot(...v); return v.map(x => x / n); })(lps(k, [0, 0, 0])) };
      else seg.vias[k] = { ...L.original };
      const huecos = [], [GX, GY, GZ] = cab.etiquetas.dims, ab = new Set();
      for (const [q, M] of Object.entries(cir.lados)) { for (const c of M.abiertas) ab.add(c); if (!M.ahora?.hueco) continue; const { dims: [X, Y], desde: a } = cab.cirugia[q]; for (const i of M.ahora.hueco) { const x = i % X + a[0], y = (i / X | 0) % Y + a[1], z = (i / (X * Y) | 0) + a[2]; if (x >= 0 && y >= 0 && z >= 0 && x < GX && y < GY && z < GZ) huecos.push(x + GX * (y + GY * z)); } }
      seg.ponerAbiertas(ab, huecos);
    } catch (e) { console.error(e); if (cab === de && L.turno === t) { L.calculando = false; L.error = true; } }
    A.pintar();
  }
  cir.alternar = clave => { const k = clave.slice(-3), L = cir.lados[k]; if (!L || !L.celdas.some(e => e.clave === clave)) return false; L.abiertas.has(clave) ? L.abiertas.delete(clave) : L.abiertas.add(clave); operar(k); return true; };
  cir.todas = k => { const L = cir.lados[k]; if (!L) return; L.abiertas = new Set(L.abiertas.size === L.celdas.length ? [] : L.celdas.map(e => e.clave)); operar(k); };
  cir.cerrar = () => { for (const k in cir.lados) if (cir.lados[k].abiertas.size) { cir.lados[k].abiertas.clear(); operar(k); } };
  cir.comparar = async k => {
    const L = cir.lados[k], de = cab; if (!L || L.comparando) return; L.comparando = true; A.pintar();
    try {
      const op = [...L.celdas.map(e => ({ n: 'Solo ' + corto(e).replace(/^./, c => c.toLowerCase()), claves: [e.clave], ids: [e.id] })), ...(L.celdas.length > 1 ? [{ n: 'Todas', claves: L.celdas.map(e => e.clave), ids: L.celdas.map(e => e.id) }] : [])];
      const { tabla } = await pedir({ lado: k, comparar: op.map(o => o.ids), luz: L.luz }); if (cab !== de) return; L.tabla = op.map((o, i) => ({ ...o, r: tabla[i] })).filter(o => o.r).sort((a, b) => b.r.mm - a.r.mm);
    } catch (e) { console.error(e); L.error = true; }
    L.comparando = false; A.pintar();
  };
  cir.texto = k => {
    const L = cir.lados[k]; if (!L) return ''; if (L.calculando) return 'Calculando'; if (L.error || !L.ahora || !L.antes) return 'No se pudo calcular.'; const d = r => r.sin ? `${mm(r.mm)}, con tramos sin aire` : mm(r.mm);
    return L.abiertas.size ? `Punto más estrecho: antes ${d(L.antes)}, ahora ${d(L.ahora)}.` : `Punto más estrecho: ${d(L.antes)}. Elegí qué abrir.`;
  };
  function armar() {
    caja.append(el('p', 'Elegí una celda para abrirla. El drenaje se recalcula y el recorrido original queda como una línea gris fina.', 'nota'));
    const f = el('div', '', 'fila'), t = el('button', 'Abrir tocando en la imagen'), c = el('button', 'Cerrar todo'); t.onclick = () => { cir.tocar = !cir.tocar; A.pintar(); }; c.onclick = cir.cerrar; f.append(t, c); caja.append(f); cir.bTocar = t; cir.bCerrar = c;
    for (const k of ['der', 'izq']) {
      const L = cir.lados[k]; if (!L) { caja.append(el('p', `Lado ${LADO[k]}: no hay un drenaje calculado.`, 'nota')); continue; }
      const d = el('div', '', 'lado'), h = el('h4', `Lado ${LADO[k]}`), g = el('div', '', 'celdas'); L.pTexto = el('p', '', 'res'); L.pTexto.setAttribute('role', 'status'); L.botones = L.celdas.map(e => { const b = el('button'), i = el('i'); i.style.background = '#' + e.color; b.append(i, corto(e)); b.onclick = () => cir.alternar(e.clave); g.append(b); return [b, e.clave]; });
      L.bTodas = el('button', 'Abrir todas'); L.bTodas.onclick = () => cir.todas(k); L.bComparar = el('button', 'Comparar aperturas'); L.bComparar.onclick = () => cir.comparar(k); const f = el('div', '', 'fila'); f.append(L.bTodas, L.bComparar); L.cTabla = el('div');
      d.append(h, L.pTexto, g, f, L.cTabla); caja.append(d); if (!L.celdas.length) { g.append(el('p', 'No hay celdas reconocidas para abrir.', 'nota')); f.hidden = true; }
    }
    caja.append(el('p', 'Supone que se reseca toda la pared compartida, sin inflamación ni cicatriz. No abre la órbita, la base del cráneo ni el piso del frontal, así que no simula un Draf IIb o III. Es para docencia y planificación, no predice el resultado.', 'nota'));
  }
  A.cambios.add(() => {
    if (!cab) return; const press = (b, v) => b.setAttribute('aria-pressed', v); press(cir.bTocar, cir.tocar); cir.bCerrar.disabled = !Object.values(cir.lados).some(L => L.abiertas.size);
    for (const [k, L] of Object.entries(cir.lados)) {
      const t = cir.texto(k); if (L.pTexto.textContent !== t) L.pTexto.textContent = t; for (const [b, c] of L.botones) press(b, L.abiertas.has(c)); L.bTodas.textContent = L.abiertas.size && L.abiertas.size === L.celdas.length ? 'Cerrar todas' : 'Abrir todas'; L.bComparar.disabled = !!L.comparando; L.bComparar.textContent = L.comparando ? 'Comparando' : 'Comparar aperturas';
      if (L.tabla && L.tabla !== L.pintada) {
        L.pintada = L.tabla; const tb = el('table'), fila = (c, ...x) => { const r = el('tr'); x.forEach((v, i) => r.append(el(i && c === 'td' ? 'td' : 'th', v))); tb.append(r); return r; }; fila('th', 'Apertura', 'Punto más estrecho'); fila('td', 'Sin abrir', mm(L.antes.mm)); for (const o of L.tabla) fila('td', o.n, mm(o.r.mm) + (o.r.sin ? ' *' : '')); L.cTabla.replaceChildren(tb); if (L.tabla.some(o => o.r.sin)) L.cTabla.append(el('p', '* Quedan tramos sin aire.', 'nota'));
      }
    }
  });
}
