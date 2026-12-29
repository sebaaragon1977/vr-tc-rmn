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
const AIRE = new Set(['maxilar', 'etmoides', 'esfenoides', 'frontal', 'drenaje', 'celda_anterior', 'celda_posterior', 'celda_medial', 'celda_lateral']);   // se ven translúcidas
export const CAMINO = 'Recorrido del drenaje';

export class Segmentos {
  constructor(vol, grupo) { this.vol = vol; this.raiz = new THREE.Group(); this.raiz.matrixAutoUpdate = false; grupo.add(this.raiz); this.grupos = []; this.gotas = []; this.puntoG = new THREE.SphereGeometry(1.15, 14, 10); }
  quitar() {
    this.raiz.traverse(o => { if (o.isMesh) { if (o.geometry !== this.puntoG) o.geometry.dispose(); o.material.dispose(); } }); this.raiz.clear(); this.grupos = []; this.gotas = []; this.cab = null;
    const u = this.vol.u; u.uEtiOn.value = false; u.uEti.value?.dispose(); u.uEti.value = null;
  }
  material(color, alfa, orden) {
    const { uLo, uHi, uPlano, uPlanoOn } = this.vol.u;                      // comparte el recorte con el volumen
    return new THREE.ShaderMaterial({ glslVersion: THREE.GLSL3, vertexShader: VERT, fragmentShader: FRAG, side: alfa < 1 ? THREE.FrontSide : THREE.DoubleSide, transparent: alfa < 1, depthWrite: alfa === 1,
      uniforms: { uLo, uHi, uPlano, uPlanoOn, uATex: { value: this.aTex }, uColor: { value: new THREE.Vector3(...[16, 8, 0].map(s => (color >> s & 255) / 255)) }, uAlfa: { value: alfa } } });
  }
  poner(s) {
    this.quitar(); this.cab = s; const u = this.vol.u;
    this.raiz.matrix.copy(this.vol.aEscena); this.raiz.matrixWorldNeedsUpdate = true;
    this.aTex = this.vol.inv.clone().multiply(this.vol.aEscena);            // LPS (mm) → textura del volumen
    const G = (n, color, conf) => { let g = this.grupos.find(g => g.nombre === n); if (!g) this.grupos.push(g = { nombre: n, color, conf, ver: true, mallas: [], ids: [], ml: 0 }); return g; };
    for (const e of s.estructuras) {
      const q = new Uint16Array(s.datos, s.base + e.v[0], e.v[1]), P = new Float32Array(q.length); for (let i = 0; i < q.length; i++) { const a = i % 3; P[i] = e.lo[a] + q[i] / 65535 * (e.hi[a] - e.lo[a]); }
      const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(P, 3)); g.setIndex(new THREE.BufferAttribute(new Uint32Array(s.datos, s.base + e.c[0], e.c[1]), 1)); g.computeVertexNormals();
      const aire = AIRE.has(e.clave.replace(/_(izq|der)$/, '')), color = parseInt(e.color, 16), m = new THREE.Mesh(g, this.material(color, aire ? .3 : 1)); m.renderOrder = aire ? 8 : 1; m.name = e.clave; this.raiz.add(m);
      const k = G(e.grupo, '#' + e.color, e.confianza); k.mallas.push(m); k.ids.push(e.id); if (e.confianza === 'estimada') k.estimada = true;
      u.uPal.value[e.id].set((color >> 16) / 255, (color >> 8 & 255) / 255, (color & 255) / 255, 1);
    }
    for (const d of Object.values(s.drenaje)) {
      const c = new THREE.CatmullRomCurve3(d.puntos.map(p => new THREE.Vector3(...p)), false, 'centripetal'), k = G(CAMINO, '#ffffff'), t = new THREE.Mesh(new THREE.TubeGeometry(c, 90, .55, 8), this.material(0xffffff, 1)); t.renderOrder = 1; this.raiz.add(t); k.mallas.push(t);
      for (let i = 0; i < 6; i++) { const p = new THREE.Mesh(this.puntoG, this.material(0x2f7dff, 1)); p.renderOrder = 1; p.userData = { c, f: i / 6, largo: c.getLength() }; this.raiz.add(p); k.mallas.push(p); this.gotas.push(p); }
    }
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
  cuadro(t) { for (const p of this.gotas) if (p.visible) p.userData.c.getPointAt((p.userData.f + t / 1000 * 9 / p.userData.largo) % 1, p.position); }   // 9 mm por segundo, del frontal al meato
}
