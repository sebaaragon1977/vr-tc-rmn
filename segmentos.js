// Estructuras segmentadas (.vrseg): superficies, colores sobre la cara de corte y recorrido del drenaje frontal.
// El archivo lo genera segmentacion/segmentar.py. Todo está en milímetros del paciente (LPS), igual que el DICOM.
import * as THREE from 'three';

export async function leerSeg(blob) {
  let b = await blob.arrayBuffer(); const m = new Uint8Array(b, 0, Math.min(2, b.byteLength));
  if (m[0] === 31 && m[1] === 139) b = await new Response(new Response(b).body.pipeThrough(new DecompressionStream('gzip'))).arrayBuffer();
  const d = new DataView(b);
  if (b.byteLength < 8 || d.getUint32(0) !== 0x56534547) throw new Error('Ese archivo no es una segmentación de este visor.');
  const n = d.getUint32(4, true), cab = JSON.parse(new TextDecoder().decode(new Uint8Array(b, 8, n)));
  if (cab.version !== 1 || cab.estructuras.length > 47) throw new Error('La segmentación es de una versión que este visor no lee.');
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
const AIRE = new Set(['maxilar', 'etmoides', 'esfenoides', 'frontal', 'drenaje', 'celda_anterior', 'celda_posterior', 'celda_medial', 'celda_lateral']);   // se ven translúcidas
export const CAMINO = 'Recorrido del drenaje';

export class Segmentos {
  constructor(vol, grupo) { this.vol = vol; this.raiz = new THREE.Group(); this.raiz.matrixAutoUpdate = false; grupo.add(this.raiz); this.grupos = []; this.gotas = []; this.aire = []; this.caras = []; this.velos = []; this.solido = true; this.puntoG = new THREE.SphereGeometry(1.15, 14, 10); }
  quitar() {
    this.raiz.traverse(o => { if (o.isMesh) { if (o.geometry !== this.puntoG) o.geometry.dispose(); o.material.dispose(); } }); this.raiz.clear(); this.grupos = []; this.gotas = []; this.aire = []; this.caras = []; this.velos = []; this.cab = null;
    const u = this.vol.u; u.uEtiOn.value = false; u.uEti.value?.dispose(); u.uEti.value = null;
  }
  material(color, alfa, orden) {
    const { uLo, uHi, uPlano, uPlanoOn } = this.vol.u;                      // comparte el recorte con el volumen
    return new THREE.ShaderMaterial({ glslVersion: THREE.GLSL3, vertexShader: VERT, fragmentShader: FRAG, side: alfa < 1 ? THREE.FrontSide : THREE.DoubleSide, transparent: alfa < 1, depthWrite: alfa === 1,
      uniforms: { uLo, uHi, uPlano, uPlanoOn, uATex: { value: this.aTex }, uColor: { value: new THREE.Vector3(...[16, 8, 0].map(s => (color >> s & 255) / 255)) }, uAlfa: { value: alfa } } });
  }
  // Copia de una malla del recorrido que se ve a través de lo sólido
  velo(m) { const v = new THREE.Mesh(m.geometry, this.material(m.userData.color, .5)); v.material.depthFunc = THREE.GreaterDepth; v.renderOrder = 2; v.matrixAutoUpdate = false; v.matrix = m.matrix; v.userData = { de: m }; this.raiz.add(v); this.velos.push(v); }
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
    const u = this.vol.u, L = u.uLo.value, H = u.uHi.value, ver = this.grupos.find(g => g.nombre === CAMINO)?.ver && u.uCorte.value; let hay = false;
    this.caras.forEach(({ uCara, mallas }, i) => {
      const e = (i - 1) >> 1, alto = !!(i & 1), v = i && (alto ? H : L).getComponent(e), on = i ? (alto ? v < .998 : v > .002) : u.uPlanoOn.value; hay ||= on;
      if (i) uCara.value.set(0, 0, 0, alto ? -v : v).setComponent(e, alto ? 1 : -1); else uCara.value.copy(u.uPlano.value).setW(-u.uPlano.value.w);
      for (const m of mallas) m.visible = on && ver;
    });
    for (const v of this.velos) v.visible = !hay && v.userData.de.visible;    // con un corte a la vista alcanza con el recorrido dibujado encima
  }
  ponerSolido(si) {
    this.solido = si; for (const m of this.aire) { const fijo = m.userData.tenue || !si, a = m.material; a.uniforms.uAlfa.value = fijo ? .3 : 1; a.transparent = fijo; a.depthWrite = !fijo; a.side = fijo ? THREE.FrontSide : THREE.DoubleSide; a.needsUpdate = true; m.renderOrder = fijo ? 8 : 1; }
  }
  poner(s) {
    this.quitar(); this.cab = s; const u = this.vol.u;
    this.raiz.matrix.copy(this.vol.aEscena); this.raiz.matrixWorldNeedsUpdate = true;
    this.aTex = this.vol.inv.clone().multiply(this.vol.aEscena);            // LPS (mm) → textura del volumen
    const G = (n, color, conf) => { let g = this.grupos.find(g => g.nombre === n); if (!g) this.grupos.push(g = { nombre: n, color, conf, ver: true, mallas: [], ids: [], ml: 0 }); return g; };
    for (const e of s.estructuras) {
      const q = new Uint16Array(s.datos, s.base + e.v[0], e.v[1]), P = new Float32Array(q.length); for (let i = 0; i < q.length; i++) { const a = i % 3; P[i] = e.lo[a] + q[i] / 65535 * (e.hi[a] - e.lo[a]); }
      const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(P, 3)); g.setIndex(new THREE.BufferAttribute(new Uint32Array(s.datos, s.base + e.c[0], e.c[1]), 1)); g.computeVertexNormals();
      const aire = AIRE.has(e.clave.replace(/_(izq|der)$/, '')), color = parseInt(e.color, 16), m = new THREE.Mesh(g, this.material(color, aire ? .3 : 1)); m.renderOrder = aire ? 8 : 1; m.name = e.clave; this.raiz.add(m); if (aire) { m.userData.tenue = e.clave.startsWith('drenaje'); this.aire.push(m); }
      const k = G(e.grupo, '#' + e.color, e.confianza); k.mallas.push(m); k.ids.push(e.id); if (e.confianza === 'estimada') k.estimada = true;
      u.uPal.value[e.id].set((color >> 16) / 255, (color >> 8 & 255) / 255, (color & 255) / 255, 1);
    }
    const camino = [];
    for (const d of Object.values(s.drenaje)) {
      const c = new THREE.CatmullRomCurve3(d.puntos.map(p => new THREE.Vector3(...p)), false, 'centripetal'), k = G(CAMINO, '#ffffff'), color = d.dudoso ? 0xffa52e : 0xffffff;   // naranja: trayecto dudoso
      const malla = (g, color) => { const m = new THREE.Mesh(g, this.material(color, 1)); m.renderOrder = 1; m.userData.color = color; this.raiz.add(m); k.mallas.push(m); this.velo(m); camino.push(m); return m; };
      malla(new THREE.TubeGeometry(c, 90, .55, 8), color);
      for (let i = 0; i < 6; i++) { const p = malla(this.puntoG, 0x2f7dff); Object.assign(p.userData, { c, f: i / 6, largo: c.getLength() }); this.gotas.push(p); }
    }
    this.armarCaras(camino); this.ponerSolido(this.solido);
    const { dims: [x, y, z], matriz, datos } = s.etiquetas, t = new THREE.Data3DTexture(new Uint8Array(s.datos, s.base + datos[0], datos[1]), x, y, z);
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
  aplicar() { const P = this.vol.u.uPal.value; for (const g of this.grupos) { for (const m of g.mallas) m.visible = g.ver; for (const i of g.ids) P[i].w = g.ver ? 1 : 0; } }
  cuadro(t) { for (const p of this.gotas) if (p.visible) p.userData.c.getPointAt((p.userData.f + t / 1000 * 9 / p.userData.largo) % 1, p.position); this.verCaras(); }   // 9 mm por segundo, del frontal al meato
}
