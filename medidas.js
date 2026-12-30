// Panel de mediciones: Keros, arterias etmoidales y Lund-Mackay, con botones que llevan al corte coronal de cada hallazgo.
const LADO = { izq: 'izquierdo', der: 'derecho' }, LADA = { izq: 'izquierda', der: 'derecha' }, mm = v => String(v).replace('.', ',') + ' mm';
const el = (t, texto, clase) => { const e = document.createElement(t); if (texto) e.textContent = texto; if (clase) e.className = clase; return e; };
const SENOS = [['maxilar', 'Maxilar'], ['etmoides_ant', 'Etmoides anterior'], ['etmoides_post', 'Etmoides posterior'], ['esfenoides', 'Esfenoides'], ['frontal', 'Frontal'], ['com', 'Complejo osteomeatal']];

export function armarMedidas(caja, m, ir) {
  caja.replaceChildren(); caja.hidden = !m; if (!m) return;
  const linea = (titulo, texto, punto, clase) => {
    const d = el('div', '', 'medida ' + (clase || '')), t = el('p'); t.append(el('b', titulo + ' '), texto); d.append(t);
    if (punto && m.normal) { const b = el('button', 'Ver corte'); b.setAttribute('aria-label', 'Ver corte: ' + titulo); b.onclick = () => ir(punto, m.normal); d.append(b); } caja.append(d);
  };
  caja.append(el('h3', 'Keros y lamela lateral'));
  for (const k of ['der', 'izq']) {
    const q = m.keros[k]; if (!q) { linea(`Lado ${LADO[k]}:`, 'no se pudo medir.'); continue; }
    linea(`Lado ${LADO[k]}: Keros ${q.tipo}, ${mm(q.mm)}.`, `Riesgo de fístula en la lamela lateral: ${q.riesgo}.${q.limite ? ' Está en el límite entre dos tipos: medilo a mano.' : ''}`, q.piso, q.riesgo === 'alto' ? 'alerta' : '');
  }
  if (m.asimetria >= 2) linea('Asimetría:', `${mm(m.asimetria)} entre los dos lados. El techo no está a la misma altura.`, null, 'alerta');
  if (Object.keys(m.arterias).length) {
    caja.append(el('h3', 'Arterias etmoidales'));
    for (const k of ['der', 'izq']) for (const [q, n] of [['ant', 'Anterior'], ['post', 'Posterior']]) {
      const a = m.arterias[k]?.[q]; if (!a) continue; const t = `${n} ${LADA[k]}:`;
      if (a.estado === 'no') { linea(t, 'no se distingue con seguridad. El botón lleva a donde suele estar.', a.punto); continue; }
      const donde = `a ${mm(a.conducto)} por delante del conducto óptico y ${mm(a.prof)} por debajo del piso intracraneal`;
      linea(t, `${a.estado === 'probable' ? 'probable, ' : ''}${donde}. ${a.colgante ? 'Cruza separada del techo, con aire por encima: cuidado al resecar celdas ahí.' : 'Va pegada al techo.'}${a.evaluable ? a.dehiscencias.length ? '' : ' No se ven dehiscencias.' : ' Con esta imagen no se puede evaluar si está dehiscente.'}`, a.punto, a.colgante ? 'alerta' : '');
      for (const d of a.dehiscencias || []) linea('Posible dehiscencia:', `entre ${mm(d.desde)} y ${mm(d.hasta)} desde la pared de la órbita, a ${mm(d.a_lamela)} de la lamela lateral. Queda ${mm(d.conducto)} por delante del conducto óptico y ${mm(d.prof)} por debajo del piso intracraneal. No traccionar ni coagular en ese punto.`, d.punto, 'alerta');
    }
  }
  const L = m.lund, tabla = el('table'), fila = (c, ...x) => { const r = el('tr'); x.forEach((v, i) => r.append(el(i && c === 'td' ? 'td' : 'th', v))); tabla.append(r); }; let faltan = 0;
  caja.append(el('h3', 'Lund-Mackay')); fila('th', 'Seno', 'Der.', 'Izq.');
  for (const [s, n] of SENOS) fila('td', n, ...['der', 'izq'].map(k => { const x = L[k][s]; if (x.ocupacion === null) { faltan++; return 's/d'; } return String(x.puntos); }));
  fila('td', 'Total por lado', String(L.der.total), String(L.izq.total)); caja.append(tabla);
  linea(`Total: ${L.total} de 24${faltan ? ' o más' : ''}.`, faltan ? `s/d: seno ausente o no reconocido (${faltan}); no suma puntos. Completalo a ojo.` : '');
  for (const x of m.avisos) caja.append(el('p', x, 'nota'));
  caja.append(el('p', 'Medición automática sin validar. El riesgo sale solo de la profundidad de Keros. Confirmá cada hallazgo en los cortes antes de operar.', 'nota'));
}
