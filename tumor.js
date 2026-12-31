// Marcar un tumor: se toca la lesión sobre la cara de corte, tumor-trabajador.js la segmenta y acá se muestran medidas y diagnósticos diferenciales.
import * as THREE from 'three';
import { sugerir, FUENTES } from './tumor-dx.js';
const PASO = { cargar: 'Preparando el cálculo', preparar: 'Buscando el plano medio de la cara', tumor: 'Buscando los límites de la lesión', hueso: 'Comparando el hueso con el otro lado' };
const LUGAR = { maxilar: 'seno maxilar', etmoides: 'etmoides', esfenoides: 'esfenoides', frontal: 'seno frontal', olfatoria: 'hendidura olfatoria', nasal: 'fosa nasal', nasofaringe: 'coana y nasofaringe' };
const ZONA = { orbita: 'Pared de la órbita', craneo: 'Base del cráneo', mejilla: 'Pared anterior del maxilar', posterior: 'Pared posterior y lateral del maxilar', paladar: 'Paladar y alvéolo', interna: 'Pared medial, cornetes y tabiques internos' };
const num = v => String(v).replace('.', ','), COLOR = [0xff3d5a, 0x4fd0ff];
const el = (t, texto, clase) => { const e = document.createElement(t); if (texto) e.textContent = texto; if (clase) e.className = clase; return e; };

export function iniciarTumor(A, caja, { cargarSeg, boton, ir, movil }) {
  const { vol, grupo } = A; let puntos = [], obrero = null, enviado = null, corriendo = false, inf = null, reloj = 0; const clinica = {};
  const T = A.tumor = { modo: '' }, marcas = new THREE.Group(); marcas.matrixAutoUpdate = false; grupo.add(marcas); const bolita = new THREE.SphereGeometry(1.3, 16, 12);
  const boto = (t, f, clase) => { const b = el('button', t, clase); b.onclick = f; return b; }, fila = (...x) => { const d = el('div', '', 'fila'); d.append(...x); return d; };
  const bDentro = boto('Tocar el tumor', () => modo('dentro')), bFuera = boto('Tocar lo que no es tumor', () => modo('fuera')), bDeshacer = boto('Deshacer punto', () => { puntos.pop(); dibujar(); }), bHacer = boto('Segmentar el tumor', () => hacer(), 'principal'), bParar = boto('Cancelar', () => { matar(); nota.textContent = ''; A.pintar(); }), bQuitar = boto('Borrar puntos', () => { puntos = []; dibujar(); });
  const nota = el('p', '', 'nota'); nota.setAttribute('role', 'status');
  const regla = (texto, min, max, paso, valor, ver) => { const l = el('label', texto + ' ', 'r'), o = el('output', ver(valor)), r = el('input'); Object.assign(r, { type: 'range', min, max, step: paso }); r.value = valor; r.oninput = () => { o.textContent = ver(+r.value); }; l.append(o, r); l.valor = () => +r.value; return l; };
  const tol = regla('Tolerancia de densidad', .5, 2, .1, 1, v => v === 1 ? 'Normal' : Math.round(v * 100) + ' %'), fuga = regla('No pasar por huecos menores a', 1, 6, .5, 3, v => num(v) + ' mm');
  const datos = el('div', '', 'datos'), informe = el('div');
  const campo = (texto, e, f) => { const l = el('label', texto); e.oninput = () => { f(e); if (inf) mostrar(); }; l.append(e); datos.append(l); return e; }, edad = el('input'), sexo = el('select'); Object.assign(edad, { type: 'number', min: 0, max: 110, inputMode: 'numeric' }); for (const [v, t] of [['', 'Sin dato'], ['F', 'Femenino'], ['M', 'Masculino']]) sexo.add(new Option(t, v));
  campo('Edad', edad, e => { clinica.edad = e.value === '' ? undefined : +e.value; }); campo('Sexo', sexo, e => { clinica.sexo = e.value; });
  for (const [k, t] of [['epistaxis', 'Epistaxis'], ['madera', 'Polvo de madera o cuero'], ['contraste', 'La TC es con contraste']]) { const i = el('input'), l = el('label', '', 'tilde'); i.type = 'checkbox'; i.onchange = () => { clinica[k] = i.checked; if (inf) mostrar(); }; l.append(i, t); datos.append(l); }
  const ayuda = el('p', '', 'nota'), panel = el('div'); panel.style.cssText = 'display:flex;flex-direction:column;gap:10px'; panel.append(fila(bDentro, bFuera), fila(bDeshacer, bQuitar), tol, fuga, fila(bHacer, bParar), nota); caja.append(ayuda, panel, el('h3', 'Datos para orientar el diagnóstico'), datos, informe);

  // Centro de la fosa nasal y los senos si ya están segmentados; si no, el del volumen
  function centro() {
    const e = A.seg.cab?.estructuras?.filter(x => /^maxilar|^etmoides/.test(x.clave)); if (e?.length) return [0, 1, 2].map(a => (Math.min(...e.map(x => x.lo[a])) + Math.max(...e.map(x => x.hi[a]))) / 2);
    if (A.plano.visible) return A.plano.position.clone().applyMatrix4(vol.aEscena.clone().invert()).toArray();
    return new THREE.Vector3(.5, .5, .5).applyMatrix4(vol.u.uA.value).applyMatrix4(vol.aEscena.clone().invert()).toArray();
  }
  function modo(m) {
    T.modo = T.modo === m ? '' : m; if (T.modo) { A.cirugia.tocar = false; A.ver.corte = true; if (!inf && !puntos.length) { ir(centro(), [0, -1, 0], /^$/); A.acc.zoom(A.seg.cab ? -1 : -3); } }   // corte limpio, sin colores encima
    A.pintar();
  }
  // Punto de la cara de corte que toca el rayo, en mm del paciente (LPS)
  function enCorte(rayo) {
    const u = vol.u, aLocal = grupo.matrixWorld.clone().invert(), M = vol.inv.clone().multiply(aLocal), o = rayo.ray.origin.clone().applyMatrix4(M), d = rayo.ray.origin.clone().add(rayo.ray.direction).applyMatrix4(M).sub(o); let a = 0, b = Infinity, corte = false; const P = u.uPlano.value;
    for (let e = 0; e < 3; e++) { const x = o.getComponent(e), v = d.getComponent(e) || 1e-9, L = u.uLo.value.getComponent(e), H = u.uHi.value.getComponent(e), i = Math.min((L - x) / v, (H - x) / v); if (i > a) { a = i; corte = v > 0 ? L > .002 : H < .998; } b = Math.min(b, Math.max((L - x) / v, (H - x) / v)); }
    if (u.uPlanoOn.value) { const n = P.x * d.x + P.y * d.y + P.z * d.z, t = (P.w - P.x * o.x - P.y * o.y - P.z * o.z) / (n || 1e-9); if (n < 0) { if (t > a) { a = t; corte = true; } } else b = Math.min(b, t); }
    return a > b || !corte || !u.uCorte.value ? null : rayo.ray.at(a, new THREE.Vector3()).applyMatrix4(aLocal).applyMatrix4(vol.aEscena.clone().invert());
  }
  T.marcar = rayo => { if (corriendo) return ''; const p = enCorte(rayo); if (!p) return 'Tocá sobre la imagen gris de la cara de corte. Podés mover el plano hasta ver la lesión.'; puntos.push({ tipo: T.modo, p: p.toArray() }); dibujar(); return ''; };
  function dibujar() {
    for (const m of marcas.children) m.material.dispose(); marcas.clear(); if (vol.aEscena) marcas.matrix.copy(vol.aEscena); marcas.matrixWorldNeedsUpdate = true;
    for (const { tipo, p } of puntos) { const m = new THREE.Mesh(bolita, new THREE.MeshBasicMaterial({ color: COLOR[+(tipo === 'fuera')], depthTest: false, transparent: true })); m.position.set(...p); m.renderOrder = 19; marcas.add(m); } A.pintar();
  }
  function matar() { clearTimeout(reloj); obrero?.terminate(); obrero = enviado = null; corriendo = false; }
  function hacer() {
    const e = A.crudo; if (!e || corriendo || boton.ocupado()) return; const dentro = puntos.filter(x => x.tipo === 'dentro').map(x => x.p); if (!dentro.length) return;
    clearTimeout(reloj); corriendo = true; nota.textContent = PASO.cargar; const m = [...e.matriz], sep = [0, 1, 2].map(c => Math.hypot(m[c], m[4 + c], m[8 + c])), t0 = performance.now();
    if (!obrero) obrero = new Worker(new URL('./tumor-trabajador.js', import.meta.url), { type: 'module' }); const w = obrero, estudio = enviado === e ? null : { q: e.q, dims: e.dims, matriz: m, lo: e.lo, hi: e.hi, grueso: e.grueso || Math.max(...sep), calibrada: !/cone beam|cbct/i.test(`${e.nombre} ${e.detalle}`) }; enviado = e;
    w.onerror = x => { console.error(x); if (w !== obrero) return; matar(); nota.textContent = 'No se pudo iniciar el cálculo. Recargá la página y probá de nuevo.'; A.pintar(); };
    w.onmessage = async ({ data: d }) => {
      if (w !== obrero) return; if (d.tipo === 'avance') { nota.textContent = PASO[d.paso] + '.'; return; }
      corriendo = false; if (d.tipo === 'error') { if (!d.sigue) matar(); nota.textContent = d.texto; return A.pintar(); }
      const b = new Blob([d.archivo]); T.modo = '';
      try { await cargarSeg(b); boton.guardable(b); nota.textContent = `Listo en ${Math.round((performance.now() - t0) / 1000)} s. Recorré los bordes en los cortes. Si se pasó, tocá lo que no es tumor; si falta, sumá puntos adentro, y segmentá de nuevo.`; } catch (x) { console.error(x); nota.textContent = x.message; }
      A.pintar(); reloj = setTimeout(() => { if (!corriendo) matar(); }, 240000);   // libera la memoria si no se retoca
    };
    w.postMessage({ estudio, previo: A.seg.cab?.datos || null, pedido: { dentro, fuera: puntos.filter(x => x.tipo === 'fuera').map(x => x.p), tol: tol.valor(), fuga: fuga.valor() / 2 } }); A.pintar();
  }
  document.getElementById('bSegmentar').addEventListener('click', () => { if (!corriendo) matar(); });

  T.quitar = () => { matar(); puntos = []; T.modo = ''; inf = null; nota.textContent = ''; informe.replaceChildren(); for (const m of marcas.children) m.material.dispose(); marcas.clear(); };
  T.poner = s => {
    inf = s.tumor || null; if (!inf) return informe.replaceChildren(); const M = inf.marcas; puntos = [...M.dentro.map(p => ({ tipo: 'dentro', p })), ...M.fuera.map(p => ({ tipo: 'fuera', p }))]; mostrar(); dibujar();
    A.seg.grupos.forEach(g => { g.ver = /lesión|pared ósea|engrosado|ojos|óptico|carótida/i.test(g.nombre); }); A.seg.aplicar(); ir(inf.profundo, [0, -1, 0], /lesión|pared ósea|engrosado|ojos|óptico|carótida/i);
  };
  function mostrar() {
    const t = inf, l = t.lado === 'der', lateral = [l ? -1 : 1, 0, 0]; informe.replaceChildren();
    const linea = (titulo, texto, punto, alerta) => { const d = el('div', '', 'medida' + (alerta ? ' alerta' : '')), p = el('p'); p.append(el('b', titulo + ' '), texto); d.append(p); if (punto) { const b = boto('Ver', () => ir(punto, [0, -1, 0], /lesión|pared ósea|engrosado|ojos|óptico|carótida|maxilar interna/i)); b.setAttribute('aria-label', 'Ver el corte: ' + titulo); d.append(b); } informe.append(d); };
    informe.append(el('h3', 'La lesión')); const lug = (t.lugar || []).filter(x => x.parte >= 8).map(x => `${LUGAR[x.zona]} ${x.parte} %`);
    linea(`${num(t.volumen_ml)} ml, lado ${l ? 'derecho' : 'izquierdo'}.`, `Mide ${t.medidas_mm.join(' × ')} mm (ancho, largo y alto).${lug.length ? ` Está en: ${lug.join(', ')}.` : ''}${t.cruza_ml >= .3 ? ` Cruza la línea media (${num(t.cruza_ml)} ml).` : ''}`, t.profundo);
    linea('Densidad:', `${t.uh} UH${t.calibrada ? '' : ' (en cone beam no es confiable)'}${t.heterogeneidad == null ? '' : t.heterogeneidad >= 9 ? ', despareja' : ', pareja'}.${t.sec_ml ? ` Hay ${num(t.sec_ml)} ml menos densos: puede ser secreción, edema o necrosis.` : ''}`);
    if (t.calcificacion) linea('Calcificación:', `${t.calcificacion.focos === 1 ? 'un foco' : t.calcificacion.focos + ' focos'} de hasta ${t.calcificacion.max_uh} UH.`, t.calcificacion.punto);
    const L = t.limites; linea('Con qué limita:', `hueso ${L.hueso} %, aire ${L.aire} %, grasa ${L.grasa} %, partes blandas ${L.blando} %.${t.corte_libre_cm2 >= 2 ? ` En ${num(t.corte_libre_cm2)} cm² toca un tejido de igual densidad: ahí el límite es estimado.` : ''}`);
    if (!t.osea) {
      const h = t.hueso; informe.append(el('h3', 'Hueso, comparado con el otro lado')); let algo = false;
      for (const z of h.zonas) if (z.falta_cm2 >= .2) { algo = true; linea(ZONA[z.zona] + ':', `falta hueso en ${num(z.falta_cm2)} cm².`, z.punto, z.zona !== 'interna'); }
      if (!h.zonas.length && h.falta_cm2 >= .3) { algo = true; linea('Falta hueso:', `${num(h.falta_cm2)} cm².`); } if (!algo) linea('Erosión:', 'no se ve una falta de pared clara.');
      if (h.expandido_cm2 >= 1) linea('Expansión:', `el hueso está corrido hacia afuera en ${num(h.expandido_cm2)} cm². Orienta a crecimiento lento.`); if (h.restos_cm2 >= 1.8) linea('Paredes conservadas:', 'quedan láminas óseas dentro de la lesión.');
      if (t.hiperostosis) linea('Hueso engrosado:', `${num(t.hiperostosis.espesor_mm)} mm, contra ${num(t.hiperostosis.otro_mm)} mm del otro lado${t.hiperostosis.focos > 1 ? `, en ${t.hiperostosis.focos} focos` : ''}. En un papiloma invertido suele marcar la inserción.`, t.hiperostosis.punto, true);
    }
    const V = t.vecinos, r = sugerir(t, clinica), S = r.signos; if (t.con_anatomia) {
      informe.append(el('h3', 'Vecinos')); let algo = false; const v = (...x) => { algo = true; linea(...x); };
      if (V.orbita?.adentro_ml >= .4) v('Órbita:', `${num(V.orbita.adentro_ml)} ml ${S.expande ? 'empujan hacia adentro de la órbita' : 'dentro de la órbita'}.`, V.orbita.punto, true);
      if (V.cerebro?.contacto_cm2 >= .3) v('Cerebro:', `contacto sin hueso visible en ${num(V.cerebro.contacto_cm2)} cm². En la TC no se distingue cuánto entra.`, V.cerebro.punto, true);
      if (S.ppf) v('Fosa pterigopalatina:', 'ocupada, sin la grasa que se ve del otro lado.', V.pterigopalatina.punto, true);
      for (const [k, n] of [['optico', 'Nervio óptico'], ['carotida', 'Carótida interna']]) for (const [s, d] of [['der', k === 'optico' ? 'derecho' : 'derecha'], ['izq', k === 'optico' ? 'izquierdo' : 'izquierda']]) { const x = V[`${k}_${s}`]; if (x) v(`${n} ${d}:`, `a ${num(x.mm)} mm${x.estimada ? ' de su trayecto, que es estimado' : ''}.`, x.punto, x.mm < 3); }
      if (!algo) linea('Vecinos:', 'no llega a la órbita, el cerebro, el nervio óptico ni la carótida.');
    }
    informe.append(el('h3', 'Qué puede ser')); for (const a of r.alertas) { const p = el('p', a, 'aviso'); p.style.marginTop = '8px'; informe.append(p); }
    if (!r.lista.length) informe.append(el('p', 'Con estos signos no puedo orientar un diagnóstico.', 'nota'));
    for (const d of r.lista) { const c = el('div', '', 'dx'); c.append(el('h4', d.nombre), el('p', `${d.nivel}. ${d.clase}.`, 'nota')); if (d.favor.length) c.append(el('p', 'A favor: ' + d.favor.join('; ') + '.')); if (d.contra.length) c.append(el('p', 'En contra: ' + d.contra.join('; ') + '.')); const f = el('p', 'Fuente: ', 'nota'); d.fuentes.forEach((k, i) => { const a = el('a', FUENTES[k][0]); a.href = FUENTES[k][1]; a.target = '_blank'; a.rel = 'noopener'; f.append(i ? ', ' : '', a); }); c.append(f); informe.append(c); }
    for (const a of t.avisos) informe.append(el('p', a, 'nota'));
    informe.append(el('p', 'Es una orientación por reglas, sin validar en pacientes. La TC no separa bien tumor de secreción: completá con resonancia con contraste. El diagnóstico lo da la biopsia.', 'nota'));
  }
  A.cambios.add(() => {
    const ct = A.estudio?.modalidad === 'CT', puede = !!A.crudo; caja.parentElement.hidden = !ct; panel.hidden = movil; bDentro.setAttribute('aria-pressed', T.modo === 'dentro'); bFuera.setAttribute('aria-pressed', T.modo === 'fuera');
    ayuda.textContent = movil ? 'El tumor se marca en la computadora. Guardá el archivo y abrilo acá junto con el estudio.' : A.seg.cab ? 'Mové el plano de corte hasta ver la lesión, tocá su centro y segmentá.' : 'Conviene segmentar primero los senos (botón de arriba): así se mide también la órbita, el nervio óptico y la carótida. Después tocá el centro de la lesión.';
    for (const b of [bDentro, bFuera]) b.disabled = !puede || corriendo; bDeshacer.disabled = bQuitar.disabled = !puntos.length || corriendo; bHacer.disabled = !puede || corriendo || boton.ocupado() || !puntos.some(x => x.tipo === 'dentro'); bHacer.textContent = corriendo ? 'Segmentando' : 'Segmentar el tumor'; bParar.hidden = !corriendo;
    marcas.visible = !movil || !!inf; if (A.cirugia.tocar && T.modo) T.modo = '';
  });
  return T;
}
