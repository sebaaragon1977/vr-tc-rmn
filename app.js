import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { prepararVolumen } from './volumen.js';
import { leerDicom } from './dicom.js';
import { Volumen } from './render.js';
import { Segmentos, leerSeg } from './segmentos.js';
import { armarMedidas } from './medidas.js';
import { iniciarBoton } from './botonseg.js';
import { iniciarCirugia } from './cirugia.js';
import { iniciarTumor } from './tumor.js';
import { iniciarXR } from './xr.js';

const $ = i => document.getElementById(i), V3 = (x, y, z) => new THREE.Vector3(x, y, z);
const CASCO = /OculusBrowser|Quest/i.test(navigator.userAgent), MOVIL = CASCO || /Android|iPhone|iPad/i.test(navigator.userAgent);
const MAX = CASCO ? 16e6 : MOVIL ? 12e6 : 60e6;                            // voxeles que se suben a la placa
const estado = (t, mal) => { $('estado').textContent = t; $('estado').className = mal ? 'mal' : ''; };

const renderer = new THREE.WebGLRenderer({ antialias: false, alpha: true, powerPreference: 'high-performance' });
renderer.setClearColor(0x15262b, 1); renderer.xr.enabled = true;
$('vista').prepend(renderer.domElement); renderer.domElement.tabIndex = 0; renderer.domElement.setAttribute('aria-label', 'Vista 3D del estudio. Arrastrá para girar y usá la rueda para acercar.');
const scene = new THREE.Scene(), camera = new THREE.PerspectiveCamera(40, 1, .02, 20);
scene.add(new THREE.HemisphereLight(0xffffff, 0x445566, 3));

// grupo = la cabeza en el espacio (1 unidad = 1 m, escala 1 = tamaño real)
const grupo = new THREE.Group(), vol = new Volumen(); grupo.add(vol.malla); scene.add(grupo);
const seg = new Segmentos(vol, grupo);
const CENTRO = V3(0, 1.25, -.55); grupo.position.copy(CENTRO);
const orb = new OrbitControls(camera, renderer.domElement); orb.enableDamping = true; orb.dampingFactor = .12;

// --- Plano de corte: su +Z local es el lado que se quita ---
const plano = new THREE.Group(); plano.visible = false; grupo.add(plano);
{
  const h = .11, g = new THREE.BufferGeometry().setFromPoints([V3(-h, -h, 0), V3(h, -h, 0), V3(h, h, 0), V3(-h, h, 0)]);
  plano.add(new THREE.LineLoop(g, new THREE.LineBasicMaterial({ color: 0xf2b13c })));
  const hoja = new THREE.Mesh(new THREE.PlaneGeometry(2 * h, 2 * h), new THREE.MeshBasicMaterial({ color: 0xf2b13c, transparent: true, opacity: .07, side: THREE.DoubleSide, depthWrite: false })); hoja.renderOrder = 6; plano.add(hoja);
}
const esfera = (r, c) => new THREE.Mesh(new THREE.SphereGeometry(r, 20, 14), new THREE.MeshStandardMaterial({ color: c, roughness: .5 }));
const mango = esfera(.011, 0xf2b13c); mango.position.set(0, -.11, 0); plano.add(mango);

// --- Caja de recorte: seis esferas ---
const caja = new THREE.Group(); grupo.add(caja);
const asas = [0, 1, 2].flatMap(eje => [0, 1].map(lado => { const m = esfera(.009, 0xeef5f4); m.userData = { eje, lado }; caja.add(m); return m; }));
const marco = new THREE.LineSegments(new THREE.EdgesGeometry(new THREE.BoxGeometry(1, 1, 1).translate(.5, .5, .5)), new THREE.LineBasicMaterial({ color: 0x8fb3b8, transparent: true, opacity: .5 }));
marco.matrixAutoUpdate = false; caja.add(marco);

const A = { grupo, vol, seg, plano, mango, caja, asas, scene, camera, renderer, orb, CENTRO, CASCO, estudio: null, estudios: [], seguirMano: false, signoMano: 1, cambios: new Set() };
A.ver = { hueso: true, piel: 1, aire: false, corte: true, huesoHU: 300, centro: 300, ancho: 2000, relleno: 0, aireLibre: true, marca: true, opaco: 1 };

const norm = v => (v - A.estudio.lo) / (A.estudio.hi - A.estudio.lo);
A.lim = (eje, lado, v) => {                                                // v en [0,1] de la textura
  const lo = vol.u.uLo.value, hi = vol.u.uHi.value, m = .03;
  if (lado) hi.setComponent(eje, THREE.MathUtils.clamp(v, lo.getComponent(eje) + m, 1)); else lo.setComponent(eje, THREE.MathUtils.clamp(v, 0, hi.getComponent(eje) - m));
  A.pintar();
};
A.aplicarPlano = () => {
  plano.updateMatrix(); const n = V3(0, 0, 1).applyQuaternion(plano.quaternion);
  vol.u.uPlanoOn.value = plano.visible; vol.plano(n, n.dot(plano.position));
};
A.pintar = () => {
  if (!A.estudio) return; const u = vol.u, v = A.ver, ct = A.estudio.modalidad === 'CT';
  u.uHuesoOn.value = v.hueso && ct; u.uAireOn.value = v.aire && ct; u.uPielModo.value = v.piel; u.uCorte.value = v.corte;
  u.uHueso.value = norm(v.huesoHU); u.uPiel.value = A.estudio.piel / 255; u.uVent.value.set(norm(v.centro - v.ancho / 2), norm(v.centro + v.ancho / 2));
  u.uOpaco.value = v.opaco; u.uRelMarca.value = v.marca; pedirRelleno();
  const lo = u.uLo.value, hi = u.uHi.value;
  for (const a of asas) { const { eje, lado } = a.userData, p = lo.clone().add(hi).multiplyScalar(.5); p.setComponent(eje, (lado ? hi : lo).getComponent(eje)); a.position.copy(p.applyMatrix4(u.uA.value)); }
  marco.matrix.copy(u.uA.value).multiply(new THREE.Matrix4().makeTranslation(lo.x, lo.y, lo.z)).multiply(new THREE.Matrix4().makeScale(hi.x - lo.x, hi.y - lo.y, hi.z - lo.z)); marco.matrixWorldNeedsUpdate = true;
  A.aplicarPlano(); A.cambios.forEach(f => f());
};

// --- Relleno de huecos: se calcula aparte para no frenar la vista ---
let obrero = null, pedido = 0, hecho = '', trabajando = false, reloj = 0;
function cargarObrero(e) {
  obrero?.terminate(); obrero = null; hecho = ''; trabajando = A.calculando = false; pedido++; clearTimeout(reloj); if (!e.cpu) return;
  obrero = new Worker(new URL('./relleno.js', import.meta.url), { type: 'module' });
  obrero.onerror = err => { console.error(err); trabajando = false; A.calculando = false; estado('No se pudo calcular el relleno de huecos.', true); };
  obrero.onmessage = ({ data }) => { trabajando = false; A.calculando = false; if (data.id !== pedido) return pedirRelleno(); if (data.total) vol.relleno(data.F, data.bloques); else vol.sinRelleno(); A.pintar(); };
  obrero.postMessage({ v: e.cpu, X: e.dims[0], Y: e.dims[1], Z: e.dims[2], esp: e.mm, piel: e.piel }, [e.cpu.buffer]); e.cpu = null;
}
function pedirRelleno() {
  if (!obrero) return; const v = A.ver, clave = [v.relleno, v.relleno && v.huesoHU, v.relleno && v.aireLibre].join(); if (clave === hecho) return;
  clearTimeout(reloj); if (!v.relleno) { hecho = clave; pedido++; A.calculando = false; vol.sinRelleno(); return; }
  A.calculando = true; reloj = setTimeout(() => { if (trabajando) { pedido++; hecho = ''; return; } hecho = clave; trabajando = true; obrero.postMessage({ id: ++pedido, hueso: Math.round(norm(v.huesoHU) * 255), mm: v.relleno, respetarAire: v.aireLibre }); }, 180);
}

// Acciones compartidas por la pantalla y el menú de VR
A.acc = {
  hueso() { A.ver.hueso = !A.ver.hueso; A.pintar(); },
  piel() { A.ver.piel = (A.ver.piel + 1) % 3; A.pintar(); },
  aire() { A.ver.aire = !A.ver.aire; A.pintar(); },
  corte() { A.ver.corte = !A.ver.corte; A.pintar(); },
  umbral(d) { A.ver.huesoHU = THREE.MathUtils.clamp(A.ver.huesoHU + d, 100, 1500); A.pintar(); },
  relleno(d) { A.ver.relleno = THREE.MathUtils.clamp(A.ver.relleno + d, 0, 8); A.pintar(); },
  aireLibre() { A.ver.aireLibre = !A.ver.aireLibre; A.pintar(); },
  opaco() { A.ver.opaco = A.ver.opaco > .9 ? .3 : A.ver.opaco > .2 ? .1 : 1; A.pintar(); },
  grupo(i) { const g = seg.grupos[i]; if (g) { g.ver = !g.ver; seg.aplicar(); A.pintar(); } },
  todas() { const v = seg.grupos.some(g => !g.ver); seg.grupos.forEach(g => { g.ver = v; }); seg.aplicar(); A.pintar(); },
  soloDrenaje() { seg.grupos.forEach(g => { g.ver = /drenaje|frontal|estrecho|lamela basal|agger|bulla|supraorbitaria|celdas (ant|post|med|lat)/i.test(g.nombre); }); seg.aplicar(); A.pintar(); },
  solido() { seg.ponerSolido(!seg.solido); A.pintar(); },
  nombres() { seg.nombres = !seg.nombres; A.pintar(); },
  cirugia(c) { A.cirugia.alternar(c); }, cirugiaCerrar() { A.cirugia.cerrar(); },
  marca() { A.ver.marca = !A.ver.marca; A.pintar(); },
  plano() { plano.visible = !plano.visible; A.seguirMano = false; A.pintar(); },
  mano() { A.seguirMano = !A.seguirMano; if (A.seguirMano) { plano.visible = true; A.signoMano = 0; } A.pintar(); },
  invertir() { A.signoMano *= -1; plano.quaternion.multiply(new THREE.Quaternion(0, 1, 0, 0)); A.pintar(); },
  zoom(d) { if (renderer.xr.isPresenting) A.zoomXR(d); else { const r = camera.position.distanceTo(orb.target); zoomA = THREE.MathUtils.clamp((zoomA || r) / PASO_ZOOM ** d, .06, 3); } },
  real() { grupo.scale.setScalar(1); A.pintar(); },
  reset() { vol.u.uLo.value.set(0, 0, 0); vol.u.uHi.value.set(1, 1, 1); plano.visible = false; A.seguirMano = false; planoInicial(); grupo.quaternion.identity(); grupo.scale.setScalar(1); if (!renderer.xr.isPresenting) { grupo.position.copy(CENTRO); camaraInicial(); } else A.ubicar?.(); A.pintar(); },
  siguiente() { const l = A.estudios, i = l.findIndex(e => e.id === A.estudio.id); abrir(l[(i + 1) % l.length]); }
};
const planoInicial = () => { $('pos').value = 0; $('giro').value = 90; $('inc').value = 0; moverPlano(); };
// Plano coronal por un punto del paciente (LPS, mm), con la cámara de frente y solo las estructuras de la base a la vista
function irAlCorte(punto, normal, ver = /^etmoidal|lamela lateral|dehiscencia/i) {
  const p = V3(...punto).applyMatrix4(vol.aEscena), n = V3(...normal).transformDirection(vol.aEscena), g = THREE.MathUtils.radToDeg(Math.atan2(n.x, n.z)), i = THREE.MathUtils.radToDeg(Math.asin(n.y)), d = n.dot(p);
  $('pos').value = Math.round(d * 1000); $('giro').value = Math.round(g); $('inc').value = Math.round(i); moverPlano();
  plano.quaternion.setFromUnitVectors(V3(0, 0, 1), n); plano.position.copy(n).multiplyScalar(d); plano.visible = true; A.seguirMano = false; A.ver.corte = true;
  seg.grupos.forEach(g => { g.ver = ver.test(g.nombre); }); seg.aplicar();
  if (!renderer.xr.isPresenting) { zoomA = 0; grupo.updateMatrixWorld(); orb.target.copy(p).applyMatrix4(grupo.matrixWorld); camera.position.copy(n).transformDirection(grupo.matrixWorld).multiplyScalar(.13 * grupo.scale.x * Math.max(1, 1 / camera.aspect)).add(orb.target); orb.update(); }
  A.pintar();
}
function moverPlano() {
  const g = THREE.MathUtils.degToRad(+$('giro').value), i = THREE.MathUtils.degToRad(+$('inc').value);
  plano.quaternion.setFromEuler(new THREE.Euler(-i, g, 0, 'YXZ')); plano.position.copy(V3(0, 0, 1).applyQuaternion(plano.quaternion).multiplyScalar(+$('pos').value / 1000));
  $('oPos').textContent = $('pos').value + ' mm'; $('oGiro').textContent = $('giro').value + '°'; $('oInc').textContent = $('inc').value + '°';
}
// Acercar y alejar con botones: la cámara va suave hasta la distancia pedida; arrastrar o usar la rueda la corta.
let zoomA = 0; const PASO_ZOOM = 1.3;
function zoomCuadro(dt) {
  if (!zoomA) return; const d = camera.position.clone().sub(orb.target), r = d.length(), n = zoomA + (r - zoomA) * Math.exp(-dt * 12);
  camera.position.copy(orb.target).addScaledVector(d, n / r); if (Math.abs(n / zoomA - 1) < .003) zoomA = 0;
}
orb.addEventListener('start', () => { zoomA = 0; });
function camaraInicial() { zoomA = 0; orb.target.copy(CENTRO); camera.position.copy(CENTRO).add(V3(.24, .05, .50).multiplyScalar((vol.radio || .17) / .17 * Math.max(1, 1 / camera.aspect))); orb.update(); }

// --- Panel de pantalla ---
const PIEL = ['Piel', 'Piel transparente', 'Piel sólida'], press = (b, v) => b.setAttribute('aria-pressed', v);
A.textoPiel = () => PIEL[A.ver.piel];
$('bHueso').onclick = A.acc.hueso; $('bPiel').onclick = A.acc.piel; $('bAire').onclick = A.acc.aire; $('bCorte').onclick = A.acc.corte; $('bPlano').onclick = A.acc.plano; $('bInvertir').onclick = A.acc.invertir; $('bReset').onclick = A.acc.reset; $('bAcercar').onclick = () => A.acc.zoom(1); $('bAlejar').onclick = () => A.acc.zoom(-1); $('bCentrar').onclick = camaraInicial;
$('bAireLibre').onclick = A.acc.aireLibre; $('bMarca').onclick = A.acc.marca; $('relleno').oninput = e => { A.ver.relleno = +e.target.value; A.pintar(); };
$('hueso').oninput = e => { A.ver.huesoHU = +e.target.value; A.pintar(); };
$('centro').oninput = e => { A.ver.centro = +e.target.value; A.pintar(); }; $('ancho').oninput = e => { A.ver.ancho = +e.target.value; A.pintar(); };
for (const i of ['pos', 'giro', 'inc']) $(i).oninput = () => { plano.visible = true; moverPlano(); A.pintar(); };
$('opaco').oninput = e => { A.ver.opaco = e.target.value / 100; A.pintar(); }; $('bTodas').onclick = A.acc.todas; $('bSoloDrenaje').onclick = A.acc.soloDrenaje; $('bSolido').onclick = A.acc.solido; $('bNombres').onclick = A.acc.nombres;
function armarGrupos() {
  $('grupos').replaceChildren(...seg.grupos.map((g, i) => {
    const b = document.createElement('button'), c = document.createElement('i'); c.style.background = g.color; b.append(c, g.nombre + (g.estimada ? ' *' : g.dudoso ? ' (dudoso)' : '')); b.onclick = () => A.acc.grupo(i); b.dataset.i = i; return b;
  }));
  const n = seg.cab, t = []; if (n) {
    for (const [k, l] of [['izq', 'izquierdo'], ['der', 'derecho']]) { const d = n.drenaje[k]; if (d) t.push(`Drenaje frontal ${l}: ${String(d.largo_mm).replace('.', ',')} mm desde el piso del seno hasta el meato medio${d.dudoso ? ' (dudoso: no hay aire continuo)' : ''}.`); }
    const IFAC = ['agger nasi', 'supra agger', 'supra agger frontal', 'bulla etmoidal', 'supra bulla', 'supra bulla frontal', 'supraorbitaria', 'septal frontal'];
    for (const [k, l] of n.lamela_basal ? [['der', 'derecho'], ['izq', 'izquierdo']] : []) {
      const c = n.celdas.filter(x => x.lado === k), hay = IFAC.filter(x => c.some(y => y.nombre === x)), no = IFAC.filter(x => !hay.includes(x));
      t.push(`Receso ${l}: ${hay.length ? hay.join(', ') : 'ninguna celda con nombre'}. No se identificó: ${no.join(', ')}.`);
    }
    if (n.lamela_basal) t.push('Los nombres (clasificación IFAC) salen de la posición de cada celda: confirmalos en los cortes.');
    t.push(...n.avisos);
  }
  armarMedidas($('medidas'), n?.medidas, irAlCorte, n?.drenaje);
  $('resumenSeg').replaceChildren(...t.map(x => { const li = document.createElement('li'); li.textContent = x; return li; }));
}
async function cargarSeg(blob, propia) {
  const s = await leerSeg(blob); if (!seg.coincide(s)) throw new Error('Esa segmentación no corresponde a este estudio.');
  seg.poner(s); A.cirugia.poner(s); Object.assign(A.ver, { opaco: .3, piel: 0 }); A.tumor.poner(s); armarGrupos(); A.pintar(); if (propia) estado('');
}
iniciarCirugia(A, $('cirugia'));
const boton = iniciarBoton(A, { $, cargarSeg, movil: MOVIL });
iniciarTumor(A, $('tumor'), { cargarSeg, boton, ir: irAlCorte, movil: MOVIL });
function armarEjes() {
  // nombra cada eje de la textura según la dirección del paciente
  const NOM = [['Derecha', 'Izquierda'], ['Abajo', 'Arriba'], ['Atrás', 'Adelante']]; $('ejes').replaceChildren();
  A.sentido = vol.ejes.map((v, eje) => { const c = [v.x, v.y, v.z], k = c.map(Math.abs).indexOf(Math.max(...c.map(Math.abs))); return { eje, k, inv: c[k] < 0 }; }).sort((a, b) => a.k - b.k);
  for (const { eje, k, inv } of A.sentido) {
    const div = document.createElement('div'); div.className = 'eje'; const fila = document.createElement('div');
    for (const lado of [0, 1]) {
      const l = document.createElement('label'), r = document.createElement('input'); l.className = 'r'; l.append(NOM[k][lado]); Object.assign(r, { type: 'range', min: 0, max: 100, step: .5, value: 0, id: `caja-${k}-${lado}` });
      const ladoT = inv ? 1 - lado : lado; r.oninput = () => A.lim(eje, ladoT, ladoT ? 1 - r.value / 100 : r.value / 100);
      A.cambios.add(r.sinc = () => { if (!r.isConnected) return A.cambios.delete(r.sinc); const u = vol.u; r.value = 100 * (ladoT ? 1 - u.uHi.value.getComponent(eje) : u.uLo.value.getComponent(eje)); });
      l.append(r); fila.append(l);
    }
    div.append(fila); $('ejes').append(div);
  }
}
A.cambios.add(() => {
  const v = A.ver, ct = A.estudio.modalidad === 'CT', un = ct ? ' UH' : '';
  press($('bHueso'), v.hueso && ct); press($('bPiel'), v.piel > 0); $('bPiel').textContent = PIEL[v.piel]; press($('bAire'), v.aire && ct); press($('bCorte'), v.corte); press($('bPlano'), plano.visible);
  $('bHueso').disabled = $('bAire').disabled = !ct; $('lHueso').hidden = !ct; $('lHueso').style.display = ct ? '' : 'none';
  $('sRelleno').hidden = !ct; $('sRelleno').style.display = ct ? '' : 'none'; $('relleno').value = v.relleno; $('oRelleno').textContent = (v.relleno ? String(v.relleno).replace('.', ',') + ' mm' : 'Apagado') + (A.calculando ? ' · calculando' : ''); press($('bAireLibre'), v.aireLibre); press($('bMarca'), v.marca);
  boton.pintar(); press($('bSolido'), seg.solido); press($('bNombres'), seg.nombres); $('sSeg').classList.toggle('sin', !seg.grupos.length); $('opaco').value = Math.round(v.opaco * 100); $('oOpaco').textContent = Math.round(v.opaco * 100) + ' %'; for (const b of $('grupos').children) press(b, seg.grupos[b.dataset.i]?.ver); $('bTodas').textContent = seg.grupos.some(g => !g.ver) ? 'Mostrar todas' : 'Ocultar todas';
  $('hueso').value = v.huesoHU; $('oHueso').textContent = v.huesoHU + ' UH'; $('centro').value = v.centro; $('ancho').value = v.ancho; $('oCentro').textContent = v.centro + un; $('oAncho').textContent = v.ancho + un;
});

// --- Estudios ---
async function bajar(e) {
  const r = await fetch(e.archivo); if (!r.ok) throw new Error('No se pudo descargar el estudio.');
  const lector = r.body.getReader(), partes = []; let n = 0;
  for (;;) { const { done, value } = await lector.read(); if (done) break; partes.push(value); n += value.length; estado(`Descargando ${e.nombre}: ${(n / 1e6).toFixed(1).replace('.', ',')} MB`); }
  let q = new Uint8Array(n), i = 0; for (const p of partes) { q.set(p, i); i += p.length; } partes.length = 0;
  if (q[0] === 31 && q[1] === 139) q = new Uint8Array(await new Response(new Response(q).body.pipeThrough(new DecompressionStream('gzip'))).arrayBuffer());   // sin Blob: con el disco casi lleno el navegador no los puede guardar
  if (q.length !== e.dims[0] * e.dims[1] * e.dims[2]) throw new Error('El archivo del estudio llegó incompleto. Probá de nuevo.');
  return { ...e, q };
}
let ocupado = false;
async function abrir(e, archivos) {
  if (ocupado) return; ocupado = true; A.cargando = true; document.querySelectorAll('#estudio,#zip,#carpeta').forEach(x => x.disabled = true);
  try {
    if (archivos) estado('Abriendo los archivos');
    const bruto = archivos ? await leerDicom(archivos, { max: MAX, avance: estado }) : await bajar(e);
    const crudo = { ...bruto }; const p = await prepararVolumen(bruto, { max: MAX, avance: estado }); estado('Subiendo a la placa de video');
    boton.estudio(null); seg.quitar(); A.cirugia.quitar(); A.tumor.quitar(); A.ver.opaco = 1; vol.poner(p); p.rg = p.bloques = null; A.estudio = p; cargarObrero(p); boton.estudio(crudo);
    if (archivos) A.estudios = [...A.estudios.filter(x => x.id !== 'propio')];
    const ct = p.modalidad === 'CT', w = p.hi - p.lo; Object.assign(A.ver, { hueso: true, piel: ct ? 1 : 2, aire: false, corte: true, huesoHU: 300 }, ct ? { centro: 300, ancho: 2000 } : { centro: Math.round(p.lo + w * .3), ancho: Math.round(w * .6) });
    for (const [i, a, b] of ct ? [['centro', -600, 1200], ['ancho', 100, 3200]] : [['centro', Math.round(p.lo), Math.round(p.hi)], ['ancho', Math.max(1, Math.round(w * .05)), Math.round(w * 1.5)]]) Object.assign($(i), { min: a, max: b, step: ct ? 10 : Math.max(1, Math.round(w / 200)) });
    vol.u.uPaso.value = vol.paso * (MOVIL ? 1.3 : .8); armarEjes(); A.acc.reset();
    armarGrupos();
    $('detalle').textContent = p.detalle; $('credito').textContent = p.credito || '';
    let o = [...$('estudio').options].find(x => x.value === 'propio'); if (archivos) { if (!o) { o = new Option('', 'propio'); $('estudio').add(o); } o.textContent = p.nombre; } else o?.remove();
    $('estudio').value = p.id; estado(p.aviso ? 'Atención: en la serie faltan cortes o la separación no es pareja.' : '');
    if (p.segmentacion) { estado('Cargando la segmentación'); const r = await fetch(p.segmentacion); if (!r.ok) throw new Error('No se pudo descargar la segmentación.'); await cargarSeg(await r.blob()); estado(''); }
  } catch (err) { console.error(err); estado(err.message || 'No se pudo abrir el estudio.', true); if (A.estudio) $('estudio').value = A.estudio.id; }
  ocupado = A.cargando = false; document.querySelectorAll('#estudio,#zip,#carpeta').forEach(x => x.disabled = false);
}
A.abrir = abrir;
$('estudio').onchange = e => { const s = A.estudios.find(x => x.id === e.target.value); if (s) abrir(s); };
async function recibir(f) {                                                 // DICOM y, si viene, su segmentación
  const s = f.find(x => /\.vrseg$/i.test(x.name)), d = f.filter(x => !/\.vrseg$/i.test(x.name));
  if (d.length) await abrir(null, d);
  if (s && !ocupado) try { await cargarSeg(s, true); } catch (e) { console.error(e); estado(e.message, true); }
}
for (const i of ['zip', 'carpeta', 'vrseg']) $(i).onchange = e => { const f = [...e.target.files]; e.target.value = ''; if (f.length) recibir(f); };
if (CASCO || !('webkitdirectory' in $('carpeta'))) $('lblCarpeta').hidden = MOVIL, $('lblCarpeta').style.display = MOVIL ? 'none' : '';
addEventListener('dragover', e => e.preventDefault()); addEventListener('drop', e => { e.preventDefault(); const f = [...e.dataTransfer.files]; if (f.length) recibir(f); });

// --- Nombre de lo que está bajo el mouse ---
if (!MOVIL) {
  const rayo = new THREE.Raycaster(), eti = $('senal'), lugar = new THREE.Vector2(); let espera = 0;
  const mirar = e => {
    espera = 0; const r = renderer.domElement.getBoundingClientRect(); lugar.set((e.clientX - r.left) / r.width * 2 - 1, 1 - (e.clientY - r.top) / r.height * 2); rayo.setFromCamera(lugar, camera);
    const t = e.buttons ? '' : seg.senalar(rayo); eti.textContent = t; eti.hidden = !t; if (t) { eti.style.left = Math.min(e.clientX - r.left + 14, r.width - eti.offsetWidth - 8) + 'px'; eti.style.top = Math.max(8, e.clientY - r.top - 34) + 'px'; }
  };
  let baja = null;                                                           // un clic sin arrastrar abre la celda, si está prendido "Abrir tocando"
  renderer.domElement.addEventListener('pointerdown', e => { baja = [e.clientX, e.clientY]; });
  renderer.domElement.addEventListener('pointerup', e => {
    if (!(A.cirugia.tocar || A.tumor.modo) || !baja || Math.hypot(e.clientX - baja[0], e.clientY - baja[1]) > 4) return; const r = renderer.domElement.getBoundingClientRect(); lugar.set((e.clientX - r.left) / r.width * 2 - 1, 1 - (e.clientY - r.top) / r.height * 2); rayo.setFromCamera(lugar, camera);
    if (A.tumor.modo) return estado(A.tumor.marcar(rayo) || '');
    const m = seg.tocada(rayo); if (m && A.cirugia.alternar(m.name)) estado(''); else estado('Ahí no hay una celda del receso para abrir.'); });
  renderer.domElement.addEventListener('pointermove', e => { clearTimeout(espera); espera = setTimeout(mirar, 60, e); }); renderer.domElement.addEventListener('pointerleave', () => { clearTimeout(espera); eti.hidden = true; });
}

// --- Cuadro a cuadro ---
let sucio = 0, escalaPix = Math.min(devicePixelRatio, 1.5);
function tamano() { const r = $('vista').getBoundingClientRect(); if (renderer.xr.isPresenting || !r.width) return; renderer.setPixelRatio(escalaPix); renderer.setSize(r.width, r.height); camera.aspect = r.width / r.height; camera.updateProjectionMatrix(); }
new ResizeObserver(tamano).observe($('vista')); tamano(); camaraInicial();
const xr = iniciarXR(A, { estado, boton: $('vr'), botonAR: $('ar'), nota: $('xrNota') });
let antes = 0, lento = 0;
renderer.setAnimationLoop((t, frame) => {
  const dt = Math.min(.1, (t - antes) / 1000); antes = t;
  if (renderer.xr.isPresenting) xr.cuadro(dt, frame);
  else { zoomCuadro(dt); orb.update(); lento = lento * .9 + dt * .1; if (lento > .06 && escalaPix > .6 && ++sucio > 40) { escalaPix *= .8; sucio = 0; tamano(); } }
  if (A.cargando && !renderer.xr.isPresenting) return;                       // mientras carga, todo el tiempo es para leer
  seg.cuadro(t, renderer.xr.isPresenting ? renderer.xr.getCamera() : camera); renderer.render(scene, camera);
});
try {
  A.estudios = await (await fetch('datos/estudios.json')).json();
  for (const e of A.estudios) $('estudio').add(new Option(e.nombre, e.id));
  await abrir(A.estudios[0]);
} catch (e) { console.error(e); estado('No se pudo cargar la lista de estudios. Podés abrir un estudio propio.', true); }
window.visor = A;
