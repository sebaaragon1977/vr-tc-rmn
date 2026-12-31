// Estructuras segmentadas (.vrseg): superficies, colores sobre la cara de corte y recorrido del drenaje frontal.
// El archivo lo genera segmentacion/segmentar.py. Todo está en milímetros del paciente (LPS), igual que el DICOM.
import * as THREE from 'three';

export async function leerSeg(blob) {
  let b = await blob.arrayBuffer(); const m = new Uint8Array(b, 0, Math.min(2, b.byteLength));
  if (m[0] === 31 && m[1] === 139) b = await new Response(new Response(b).body.pipeThrough(new DecompressionStream('gzip'))).arrayBuffer();
  const d = new DataView(b);
  if (b.byteLength < 8 || d.getUint32(0) !== 0x56534547) throw new Error('Ese archivo no es una segmentación de este visor.');
  const n = d.getUint32(4, true), cab = JSON.parse(new TextDecoder().decode(new Uint8Array(b, 8, n)));
  if (cab.version !== 1 || cab.estructuras.length > 63) throw new Error('La segmentación es de una versión que este visor no lee.');
  return { ...cab, datos: b, base: 8 + n };
}

const VERT = `
uniform mat4 uATex; out vec3 vTex, vN, vV;
void main() { vec4 q = modelViewMatrix * vec4(position, 1.); vTex = (uATex * vec4(position, 1.)).xyz; vN = normalMatrix * normal; vV = q.xyz; gl_Position = projectionMatrix * q; }`;
const FRAG = `
precision highp float; uniform vec3 uColor, uLo, uHi; uniform vec4 uPlano; uniform bool uPlanoOn; uniform float uAlfa;
in vec3 vTex, vN, vV; out vec4 color;
void main() {
  if (any(lessThan(vTex, uLo)) || any(greaterThan(vTex, uHi)) || (uPlanoOn && dot(uPlano.xyz, vTex) > uPlano.w)) discard;
  float d = abs(dot(normalize(vN), normalize(vV)));
  color = vec4(uColor * (.34 + .66 * d) + .14 * pow(d, 24.), uAlfa < 1. ? min(.95, uAlfa + .55 * pow(1. - d, 2.)) : 1.);
}`;
// El recorrido proyectado sobre una cara de corte: blanco con borde oscuro, y más tenue cuanto más lejos del corte está.
const VERT_CORTE = `
uniform mat4 uATex; uniform vec4 uCara; uniform vec3 uLugar; uniform float uGrosor; out vec3 vTex; out float vD, vLejos; flat out float vLado;
void main() {
  vec4 pl = transpose(uATex) * uCara; pl /= length(pl.xyz); float s = dot(pl, vec4(position + uLugar, 1.)); vD = s; vLejos = dot(normal, pl.xyz);
  vec3 q = position + uLugar + normal * uGrosor; q -= (dot(pl, vec4(q, 1.)) - .3) * pl.xyz; vTex = (uATex * vec4(q, 1.)).xyz;
  vLado = dot(pl, inverse(modelMatrix) * vec4(cameraPosition, 1.)); gl_Position = projectionMatrix * modelViewMatrix * vec4(q, 1.);
}`;
const FRAG_CORTE = `
precision highp float; uniform vec3 uColor, uLo, uHi; uniform vec4 uPlano; uniform bool uPlanoOn;
in vec3 vTex; in float vD, vLejos; flat in float vLado; out vec4 color;
void main() {
  if (vLado < 0. || any(lessThan(vTex, uLo - .006)) || any(greaterThan(vTex, uHi + .006)) || (uPlanoOn && dot(uPlano.xyz, vTex) > uPlano.w + .006)) discard;
  float a = mix(1., .5, smoothstep(1.5, 3., abs(vD))) * (1. - smoothstep(8., 14., abs(vD))); if (a < .02) discard;
  color = vec4(mix(vec3(.02, .05, .12), uColor, smoothstep(.5, .72, abs(vLejos))), a);
}`;
const AIRE = { has: c => /^(maxilar|etmoides|esfenoides|frontal|drenaje|celda)/.test(c) };   // se ven translúcidas
export const CAMINO = 'Recorrido del drenaje', ESTRECHO = 'Punto más estrecho';
const CON_CARTEL = /^(tumor$|tumor_hiper|tumor_erosion|celda|basal|etmoides_(ant|post)|esfenoides|frontal|optico|carotida|etmant|etmpost|maxilar)/;
function cartel(texto, color) {                                           // cartel con el nombre, siempre de frente; el tamaño está en mm
  const l = document.createElement('canvas'), g = l.getContext('2d'), F = '600 44px system-ui, sans-serif'; g.font = F; l.width = Math.ceil(g.measureText(texto).width) + 76; l.height = 68;
  g.font = F; g.fillStyle = 'rgba(16,30,34,.86)'; g.beginPath(); g.roundRect(0, 0, l.width, 68, 16); g.fill(); g.fillStyle = color; g.beginPath(); g.arc(30, 34, 12, 0, 7); g.fill(); g.fillStyle = '#eef5f4'; g.textBaseline = 'middle'; g.fillText(texto, 56, 36);
  const t = new THREE.CanvasTexture(l); t.colorSpace = THREE.SRGBColorSpace; const s = new THREE.Sprite(new THREE.SpriteMaterial({ map: t, depthTest: false, depthWrite: false, toneMapped: false })); s.scale.set(1.9 * l.width / 68, 1.9, 1); s.renderOrder = 20; return s;
}

export class Segmentos {
  constructor(vol, grupo) { this.vol = vol; this.raiz = new THREE.Group(); this.raiz.matrixAutoUpdate = false; grupo.add(this.raiz); this.grupos = []; this.gotas = []; this.aire = []; this.caras = []; this.velos = []; this.solido = true; this.carteles = []; this.nombres = true; this.puntoG = new THREE.SphereGeometry(1.15, 14, 10); }
  quitar() {
    for (const c of this.carteles) { c.s.material.map.dispose(); c.s.material.dispose(); } this.carteles = []; this.raiz.traverse(o => { if (o.isMesh) { if (o.geometry !== this.puntoG) o.geometry.dispose(); o.material.dispose(); } }); this.raiz.clear(); this.grupos = []; this.gotas = []; this.aire = []; this.caras = []; this.velos = []; this.camino = []; this.cab = null;
    const u = this.vol.u; u.uEtiOn.value = false; u.uEti.value?.dispose(); u.uEti.value = null;
  }
  material(color, alfa, orden) {
    const { uLo, uHi, uPlano, uPlanoOn } = this.vol.u;                      // comparte el recorte con el volumen
    return new THREE.ShaderMaterial({ glslVersion: THREE.GLSL3, vertexShader: VERT, fragmentShader: FRAG, side: alfa < 1 ? THREE.FrontSide : THREE.DoubleSide, transparent: alfa < 1, depthWrite: alfa === 1,
      uniforms: { uLo, uHi, uPlano, uPlanoOn, uATex: { value: this.aTex }, uColor: { value: new THREE.Vector3(...[16, 8, 0].map(s => (color >> s & 255) / 255)) }, uAlfa: { value: alfa } } });
  }
  // Copia de una malla del recorrido que se ve a través de lo sólido
  velo(m) { const v = new THREE.Mesh(m.geometry, this.material(m.userData.color, .85)); v.material.depthFunc = THREE.GreaterDepth; v.renderOrder = 2; v.matrixAutoUpdate = false; v.matrix = m.matrix; v.userData = { de: m }; this.raiz.add(v); this.velos.push(v); }
  // Las siete caras posibles del corte: el plano libre y los lados de la caja
  armarCaras(tubos) {
    const { uLo, uHi, uPlano, uPlanoOn } = this.vol.u; this.caras = [];
    for (let i = 0; i < 7; i++) {
      const uCara = { value: new THREE.Vector4() }, mallas = [], mat = (c, lugar) => new THREE.ShaderMaterial({ glslVersion: THREE.GLSL3, vertexShader: VERT_CORTE, fragmentShader: FRAG_CORTE, transparent: true, depthWrite: false, side: THREE.FrontSide,
        uniforms: { uLo, uHi, uPlano, uPlanoOn, uCara, uATex: { value: this.aTex }, uGrosor: { value: .35 }, uColor: { value: new THREE.Vector3(...[16, 8, 0].map(s => (c >> s & 255) / 255)) }, uLugar: { value: lugar } } });
      for (const t of tubos) { const m = new THREE.Mesh(t.geometry, mat(t.userData.color, t.position)); m.renderOrder = t.userData.c ? 7 : 6; m.frustumCulled = false; this.raiz.add(m); mallas.push(m); }
      this.caras.push({ uCara, mallas });
    }
  }
  verCaras() {
    const u = this.vol.u, L = u.uLo.value, H = u.uHi.value, ver = this.grupos.find(g => g.nombre === CAMINO)?.ver && u.uCorte.value; let hay = false; this.caraOn ||= [];
    this.caras.forEach(({ uCara, mallas }, i) => {
      const e = (i - 1) >> 1, alto = !!(i & 1), v = i && (alto ? H : L).getComponent(e), on = i ? (alto ? v < .998 : v > .002) : u.uPlanoOn.value; hay ||= on; this.caraOn[i] = on;
      if (i) uCara.value.set(0, 0, 0, alto ? -v : v).setComponent(e, alto ? 1 : -1); else uCara.value.copy(u.uPlano.value).setW(-u.uPlano.value.w);
      for (const m of mallas) m.visible = on && ver;
    });
    for (const v of this.velos) v.visible = !hay && v.userData.de.visible;    // con un corte a la vista alcanza con el recorrido dibujado encima
  }
  ponerSolido(si) {
    this.solido = si; for (const m of this.aire) { const fijo = m.userData.tenue || !si, a = m.material; a.uniforms.uAlfa.value = fijo ? .3 : 1; a.transparent = fijo; a.depthWrite = !fijo; a.side = fijo ? THREE.FrontSide : THREE.DoubleSide; a.needsUpdate = true; m.renderOrder = fijo ? 8 : 1; }
  }
  grupoDe(n, color, conf) { let g = this.grupos.find(g => g.nombre === n); if (!g) this.grupos.push(g = { nombre: n, color, conf, ver: true, mallas: [], ids: [], ml: 0 }); return g; }
  // Recorridos animados y anillos. Con una cirugía virtual hecha, el recorrido original queda como una línea fina gris.
  dibujarVias() {
    const viejas = [...(this.camino || []), ...this.velos, ...this.caras.flatMap(c => c.mallas)]; for (const m of viejas) { this.raiz.remove(m); if (m.geometry !== this.puntoG) m.geometry.dispose(); m.material.dispose(); }
    this.camino = []; this.velos = []; this.caras = []; this.gotas = []; for (const n of [CAMINO, ESTRECHO]) { const g = this.grupos.find(g => g.nombre === n); if (g) { g.mallas = []; g.dudoso = false; } }
    const tubos = [];
    for (const d of Object.values(this.vias)) {
      const curva = q => new THREE.CatmullRomCurve3(q.map(p => new THREE.Vector3(...p)), false, 'centripetal'), c = curva(d.puntos), k = this.grupoDe(CAMINO, '#ffffff'); if (d.dudoso) k.dudoso = true;
      const malla = (g, color, grupo = k) => { const m = new THREE.Mesh(g, this.material(color, 1)); m.renderOrder = 1; m.userData.color = color; this.raiz.add(m); grupo.mallas.push(m); this.velo(m); this.camino.push(m); return m; };
      tubos.push(malla(new THREE.TubeGeometry(c, 90, .55, 8), 0xffffff)); if (d.antes) malla(new THREE.TubeGeometry(curva(d.antes), 90, .22, 6), 0x9aa5a8);
      for (let i = 0; i < 6; i++) { const p = malla(this.puntoG, 0x2f7dff); Object.assign(p.userData, { c, f: i / 6, largo: c.getLength() }); this.gotas.push(p); tubos.push(p); }
      if (d.punto) {                                                          // anillo en el punto más estrecho
        const m = malla(new THREE.TorusGeometry(Math.max(1.1, d.mm / 2 + .5), .32, 10, 36), 0xf2b13c, this.grupoDe(ESTRECHO, '#f2b13c')); m.position.set(...d.punto); m.quaternion.setFromUnitVectors(new THREE.Vector3(0, 0, 1), new THREE.Vector3(...d.eje));
        m.updateMatrix(); m.userData.nombre = `${ESTRECHO} del drenaje: ${String(d.mm).replace('.', ',')} mm`;
      }
    }
    this.armarCaras(tubos);
  }
  // Celdas abiertas en la cirugía virtual: se sacan del 3D y se oscurecen en el corte. abiertas: claves; huecos: índices de la grilla de etiquetas
  ponerAbiertas(abiertas, huecos) {
    for (const g of this.grupos) for (const m of g.mallas) if (m.name) m.userData.abierta = abiertas.has(m.name);
    const { datos } = this.cab.etiquetas, t = this.vol.u.uEti.value, D = t.image.data; D.set(new Uint8Array(this.cab.datos, this.cab.base + datos[0], datos[1])); for (const i of huecos) D[i] = 63;
    t.needsUpdate = true; this.vol.u.uPal.value[63].set(.03, .1, .14, 1); this.dibujarVias(); this.aplicar(); this.claveCorte = null;
  }
  poner(s) {
    this.quitar(); this.cab = s; const u = this.vol.u;
    this.raiz.matrix.copy(this.vol.aEscena); this.raiz.matrixWorldNeedsUpdate = true;
    this.aTex = this.vol.inv.clone().multiply(this.vol.aEscena);            // LPS (mm) → textura del volumen
    const G = (...a) => this.grupoDe(...a);
    for (const e of s.estructuras) {
      const q = new Uint16Array(s.datos, s.base + e.v[0], e.v[1]), P = new Float32Array(q.length); for (let i = 0; i < q.length; i++) { const a = i % 3; P[i] = e.lo[a] + q[i] / 65535 * (e.hi[a] - e.lo[a]); }
      const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(P, 3)); g.setIndex(new THREE.BufferAttribute(new Uint32Array(s.datos, s.base + e.c[0], e.c[1]), 1)); g.computeVertexNormals();
      const aire = AIRE.has(e.clave.replace(/(_vel)?_(izq|der)$/, '')), tum = e.clave === 'tumor', color = parseInt(e.color, 16), m = new THREE.Mesh(g, this.material(color, aire ? .3 : tum ? .55 : 1)); m.renderOrder = aire ? 8 : tum ? 7 : 1; m.name = e.clave; m.userData.nombre = `${e.nombre}, ${String(e.volumen_ml).replace('.', ',')} ml`; this.raiz.add(m); if (aire) { m.userData.tenue = e.clave.startsWith('drenaje'); this.aire.push(m); }
      const k = G(e.grupo, '#' + e.color, e.confianza); k.mallas.push(m); k.ids.push(e.id); if (e.confianza === 'estimada') k.estimada = true;
      u.uPal.value[e.id].set((color >> 16) / 255, (color >> 8 & 255) / 255, (color & 255) / 255, 1);
    }
    this.vias = Object.fromEntries(Object.entries(s.drenaje).map(([k, d]) => [k, { puntos: d.puntos, dudoso: d.dudoso, punto: d.via?.punto, eje: d.via?.eje, mm: d.via?.mm }])); this.dibujarVias();
    for (const g of this.grupos) for (const m of g.mallas) if (CON_CARTEL.test(m.name)) {
      m.geometry.computeBoundingBox(); const c = cartel(g.nombre, g.color); m.geometry.boundingBox.getCenter(c.position); this.raiz.add(c); this.carteles.push({ s: c, m, centro: c.position.clone(), grupo: g.nombre, id: s.estructuras.find(e => e.clave === m.name).id });
    }
    this.ponerSolido(this.solido);
    const { dims: [x, y, z], matriz, datos } = s.etiquetas, t = new THREE.Data3DTexture(new Uint8Array(s.datos, s.base + datos[0], datos[1]).slice(), x, y, z);
    t.format = THREE.RedFormat; t.minFilter = t.magFilter = THREE.NearestFilter; t.unpackAlignment = 1; t.needsUpdate = true; u.uEti.value = t; u.uEtiOn.value = true;
    const deTex = new THREE.Matrix4().set(x, 0, 0, -.5, 0, y, 0, -.5, 0, 0, z, -.5, 0, 0, 0, 1);
    u.uEtiM.value.copy(new THREE.Matrix4().set(...matriz, 0, 0, 0, 1).multiply(deTex)).invert().multiply(this.vol.aEscena.clone().invert()).multiply(u.uA.value);
    this.aplicar();
  }
  // ¿La segmentación cae dentro de este estudio? Evita mezclar la de otro paciente.
  coincide(s) {
    const { dims: d, matriz: m } = s.etiquetas, c = d.map(n => (n - 1) / 2), p = new THREE.Vector3(...[0, 1, 2].map(r => m[r * 4] * c[0] + m[r * 4 + 1] * c[1] + m[r * 4 + 2] * c[2] + m[r * 4 + 3])).applyMatrix4(this.vol.aEscena).applyMatrix4(this.vol.inv);
    return [p.x, p.y, p.z].every(v => v > .1 && v < .9);
  }
  dentro(q) { const u = this.vol.u, L = u.uLo.value, H = u.uHi.value; return q.x >= L.x - .002 && q.y >= L.y - .002 && q.z >= L.z - .002 && q.x <= H.x + .002 && q.y <= H.y + .002 && q.z <= H.z + .002 && !(u.uPlanoOn.value && u.uPlano.value.x * q.x + u.uPlano.value.y * q.y + u.uPlano.value.z * q.z > u.uPlano.value.w + .002); }
  // Nombre de la estructura que toca un rayo: primero la cara de corte, después las superficies
  senalar(rayo) { return this.tocada(rayo)?.userData.nombre || ''; }
  tocada(rayo) {
    if (!this.cab) return null; const u = this.vol.u, aLps = this.raiz.matrixWorld.clone().invert(), M = this.aTex.clone().multiply(aLps), o = rayo.ray.origin.clone().applyMatrix4(M), d = rayo.ray.origin.clone().add(rayo.ray.direction).applyMatrix4(M).sub(o);
    let a = 0, b = Infinity, corte = false; const P = u.uPlano.value, L = u.uLo.value, H = u.uHi.value;
    for (let e = 0; e < 3; e++) { const x = o.getComponent(e), v = d.getComponent(e) || 1e-9, t1 = (L.getComponent(e) - x) / v, t2 = (H.getComponent(e) - x) / v, i = Math.min(t1, t2); if (i > a) { a = i; corte = v > 0 ? L.getComponent(e) > .002 : H.getComponent(e) < .998; } b = Math.min(b, Math.max(t1, t2)); }
    if (u.uPlanoOn.value) { const n = P.x * d.x + P.y * d.y + P.z * d.z, t = (P.w - P.x * o.x - P.y * o.y - P.z * o.z) / (n || 1e-9); if (n < 0) { if (t > a) { a = t; corte = true; } } else b = Math.min(b, t); }
    if (a > b) return null;
    if (corte && u.uCorte.value) {
      const { dims: D, matriz, datos } = this.cab.etiquetas, q = rayo.ray.at(a + 1e-4, new THREE.Vector3()).applyMatrix4(aLps).applyMatrix4(new THREE.Matrix4().set(...matriz, 0, 0, 0, 1).invert()).round();
      const id = q.x >= 0 && q.y >= 0 && q.z >= 0 && q.x < D[0] && q.y < D[1] && q.z < D[2] ? new Uint8Array(this.cab.datos, this.cab.base + datos[0], datos[1])[q.x + D[0] * (q.y + D[1] * q.z)] : 0;
      if (id && u.uPal.value[id].w) return this.raiz.children.find(m => m.name && m.name === this.cab.estructuras.find(e => e.id === id)?.clave) || null;
    }
    const m = this.grupos.filter(g => g.ver).flatMap(g => g.mallas).filter(m => m.userData.nombre && m.visible);
    return rayo.intersectObjects(m, false).find(h => this.dentro(h.point.clone().applyMatrix4(M)))?.object || null;
  }
  aplicar() { const P = this.vol.u.uPal.value; for (const g of this.grupos) { for (const m of g.mallas) m.visible = g.ver && !m.userData.abierta; for (const i of g.ids) P[i].w = g.ver ? 1 : 0; } }
  // Dónde cruza cada estructura las caras de corte a la vista: centro de su mayor sección
  secciones() {
    const { dims: [X, Y, Z], matriz, datos } = this.cab.etiquetas, E = new Uint8Array(this.cab.datos, this.cab.base + datos[0], datos[1]), u = this.vol.u, aLps = new THREE.Matrix4().set(...matriz, 0, 0, 0, 1), M = this.aTex.clone().multiply(aLps), R = {};
    this.caras.forEach(({ uCara, mallas }, k) => {
      if (!mallas.length || !this.caraOn[k]) return; const c = uCara.value.clone().applyMatrix4(M.clone().transpose()), n = Math.hypot(c.x, c.y, c.z), S = {};   // el plano, en índices de la grilla de etiquetas
      for (let z = 0; z < Z; z += 2) for (let y = 0; y < Y; y += 2) { const r = (c.y * y + c.z * z + c.w) / n, a = c.x / n; for (let x = 0; x < X; x += 2) { if (Math.abs(r + a * x) > 1) continue; const id = E[x + X * (y + Y * z)]; if (id) { const q = S[id] ||= [0, 0, 0, 0]; q[0] += x; q[1] += y; q[2] += z; q[3]++; } } }
      for (const id in S) { const [x, y, z, m] = S[id]; if (m > 3 && m > (R[id]?.m || 0)) R[id] = { m, p: new THREE.Vector3(x / m, y / m, z / m).applyMatrix4(aLps) }; }
    });
    return R;
  }
  // Carteles sin pisarse: gana el más cercano; de lejos no se muestran
  verCarteles(t, camara) {
    if (!this.carteles.length || !camara || t - (this.ultimo || 0) < 180) return; this.ultimo = t; const u = this.vol.u, hayCorte = this.caraOn?.some(Boolean) && u.uCorte.value;
    const clave = hayCorte ? JSON.stringify([u.uLo.value, u.uHi.value, u.uPlanoOn.value, u.uPlano.value]) : ''; if (clave !== this.claveCorte) { this.claveCorte = clave; this.seccion = hayCorte ? this.secciones() : null; }
    const ojo = new THREE.Vector3().setFromMatrixPosition(camara.matrixWorld), esc = this.raiz.matrixWorld.getMaxScaleOnAxis(), puestos = [], usados = new Set(), p = new THREE.Vector3();
    const orden = this.carteles.map(c => { const q = this.seccion ? this.seccion[c.id]?.p : c.centro; c.s.visible = false; if (!this.nombres || !c.m.visible || !q || !this.seccion && !this.dentro(p.copy(q).applyMatrix4(this.aTex))) return null; c.s.position.copy(q); return { c, d: p.copy(q).applyMatrix4(this.raiz.matrixWorld).distanceTo(ojo) }; }).filter(Boolean).sort((a, b) => this.seccion ? this.seccion[b.c.id].m - this.seccion[a.c.id].m : a.d - b.d);
    for (const { c, d } of orden) {
      const alto = c.s.scale.y * esc / d; if (alto < .008 || !this.seccion && usados.has(c.grupo)) continue;   // menos de medio grado no se lee
      p.copy(c.s.position).applyMatrix4(this.raiz.matrixWorld).applyMatrix4(camara.matrixWorldInverse); if (p.z > 0) continue; const x = -p.x / p.z, y = -p.y / p.z, w = alto * c.s.scale.x / c.s.scale.y / 2;
      if (puestos.some(q => Math.abs(q.x - x) < q.w + w && Math.abs(q.y - y) < (q.h + alto) / 2)) continue; puestos.push({ x, y, w, h: alto }); usados.add(c.grupo); c.s.visible = true;
    }
  }
  cuadro(t, camara) { for (const p of this.gotas) if (p.visible) p.userData.c.getPointAt((p.userData.f + t / 1000 * 9 / p.userData.largo) % 1, p.position); this.verCaras(); this.verCarteles(t, camara); }   // 9 mm por segundo, del frontal al meato
}
