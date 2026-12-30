// Trazado de rayos sobre la textura 3D: superficies (hueso, piel, aire) y tomografía en la cara de corte.
import * as THREE from 'three';

const VERT = `
uniform vec3 uLo, uHi;
out vec3 vTex; flat out vec3 vCam;
void main() {
  vec3 p = mix(uLo, uHi, position);
  vTex = p; vCam = (inverse(modelMatrix) * vec4(cameraPosition, 1.)).xyz;
  gl_Position = projectionMatrix * modelViewMatrix * vec4(p, 1.);
}`;
const FRAG = `
precision highp float; precision highp sampler3D;
uniform mat4 modelViewMatrix, projectionMatrix;
uniform sampler3D uVol, uBlo, uRel;
uniform bool uRelOn, uRelMarca;
uniform vec3 uLo, uHi, uDim, uBDim; uniform mat4 uA; uniform mat3 uNor;   // uA: textura → paciente (m)
uniform vec4 uPlano; uniform bool uPlanoOn;                                // en textura: dot(n,p)-d > 0 se quita
uniform float uHueso, uPiel, uPaso; uniform bool uHuesoOn, uAireOn, uCorte; uniform int uPielModo;  // 0 no, 1 transparente, 2 sólida
uniform vec2 uVent; uniform float uOpaco;                                  // opacidad de hueso y piel
uniform bool uEtiOn; uniform sampler3D uEti; uniform mat4 uEtiM; uniform vec4 uPal[64];
in vec3 vTex; flat in vec3 vCam; out vec4 color;

vec2 vol(vec3 p) { return texture(uVol, p).rg; }
float rel(vec3 p) { return uRelOn ? texture(uRel, p).r : 0.; }
const float RU = .36;                                                       // borde de la superficie rellenada
vec3 gradRel(vec3 p) {
  vec3 e = 1. / uDim, g = vec3(rel(p + vec3(e.x,0,0)) - rel(p - vec3(e.x,0,0)), rel(p + vec3(0,e.y,0)) - rel(p - vec3(0,e.y,0)), rel(p + vec3(0,0,e.z)) - rel(p - vec3(0,0,e.z)));
  vec3 n = uNor * (g * uDim); float l = length(n); return l > 1e-6 ? n / l : vec3(0);
}
vec3 grad(vec3 p, int c) {
  vec3 e = 1. / uDim; vec3 g;
  g.x = vol(p + vec3(e.x,0,0))[c] - vol(p - vec3(e.x,0,0))[c];
  g.y = vol(p + vec3(0,e.y,0))[c] - vol(p - vec3(0,e.y,0))[c];
  g.z = vol(p + vec3(0,0,e.z))[c] - vol(p - vec3(0,0,e.z))[c];
  vec3 n = uNor * (g * uDim); float l = length(n); return l > 1e-6 ? n / l : vec3(0);
}
void main() {
  vec3 d = vTex - vCam; float L = length(mat3(uA) * d); d /= L;            // t en metros reales
  vec3 a = (uLo - vCam) / d, b = (uHi - vCam) / d, mi = min(a, b), ma = max(a, b);
  float t0 = max(max(mi.x, mi.y), mi.z), t1 = min(min(ma.x, ma.y), ma.z);
  bool cara = t0 > 0.;                                                     // el rayo entra por una cara, no arranca adentro
  if (uPlanoOn) {
    float h = dot(uPlano.xyz, vCam) - uPlano.w, v = dot(uPlano.xyz, d);
    if (abs(v) < 1e-9) { if (h > 0.) discard; }
    else { float t = -h / v; if (v < 0.) { if (t > max(t0, 0.)) cara = true; t0 = max(t0, t); } else t1 = min(t1, t); }
  }
  t0 = max(t0, .03); if (t1 <= t0) discard;

  vec3 V = normalize(mat3(uA) * d), col = vec3(0); float alfa = 0., tHit = -1.; int tipo = 0;
  vec3 p = vCam + d * (t0 + 1e-5); vec2 s = vol(p);
  if (cara && uCorte && s.g > .3) {                                        // cara de corte: se ve la tomografía
    float g = clamp((s.r - uVent.x) / (uVent.y - uVent.x), 0., 1.);
    col = vec3(g) * vec3(.97, .985, 1.);
    if (uAireOn && s.g > .75) col = mix(col, vec3(.10, .62, .72), .75);
    if (uHuesoOn && uRelMarca && s.r <= uHueso && rel(p) > RU) col = mix(col, vec3(.95, .62, .25), .5);
    if (uEtiOn) {                                                          // estructuras segmentadas sobre el corte
      vec3 q = (uEtiM * vec4(p, 1.)).xyz;
      if (all(greaterThan(q, vec3(0))) && all(lessThan(q, vec3(1)))) { vec4 c = uPal[int(texture(uEti, q).r * 255. + .5)]; col = mix(col, c.rgb, .6 * c.a); }
    }
    tHit = t0; tipo = 4;
  } else {
    bool dentro = s.g > .3, piel = uPielModo == 0 || (dentro && uPielModo == 1);
    vec3 inv = 1. / d, sg = step(0., d);
    float t = t0, ant = t0; vec3 velo = vec3(0); float av = 0.;
    for (int i = 0; i < 420; i++) {
      if (t > t1) break;
      p = vCam + d * t;
      vec3 cel = floor(p * uDim / 8.); vec2 m = texelFetch(uBlo, ivec3(clamp(cel, vec3(0), uBDim - 1.)), 0).rg;
      bool util = (uHuesoOn && m.r >= uHueso) || (uAireOn && m.g >= .75) || (!piel && m.r >= uPiel);
      if (!util) { vec3 sal = ((cel + sg) * 8. / uDim - vCam) * inv; ant = t; t = max(min(min(sal.x, sal.y), sal.z), t) + 1e-4; continue; }
      s = vol(p); int h = 0;
      if (uHuesoOn && s.r > uHueso) h = 1; else if (uHuesoOn && rel(p) > RU) h = 5; else if (uAireOn && s.g > .75) h = 2; else if (!piel && s.r > uPiel) h = 3;
      if (h > 0) {
        float x0 = ant, x1 = t;
        if (t > t0) for (int k = 0; k < 5; k++) { float x = .5 * (x0 + x1); vec2 q = vol(vCam + d * x); bool in_ = h == 1 ? q.r > uHueso : h == 5 ? rel(vCam + d * x) > RU : h == 2 ? q.g > .75 : q.r > uPiel; if (in_) x1 = x; else x0 = x; }
        if (h == 3 && uPielModo == 1) {
          vec3 n = grad(vCam + d * x1, 0); float r = 1. - abs(dot(n, V)); av = .07 + .5 * r * r * r; velo = vec3(.93, .74, .64); piel = true; ant = t; t += uPaso; continue;
        }
        tHit = x1; tipo = h; break;
      }
      ant = t; t += uPaso;
    }
    if (tipo > 0) {
      vec3 n = tipo == 5 ? gradRel(vCam + d * tHit) : grad(vCam + d * tHit, tipo == 2 ? 1 : 0); bool plano = tHit <= t0 + 1e-5;
      float di = plano ? .8 : abs(dot(n, V)), up = plano ? 0. : (tipo == 2 ? n.y : -n.y);
      vec3 base = tipo == 1 || (tipo == 5 && !uRelMarca) ? vec3(.93, .87, .76) : tipo == 5 ? vec3(.94, .73, .47) : tipo == 2 ? vec3(.20, .72, .80) : vec3(.86, .64, .54);
      col = base * (.16 + .74 * di + .12 * up) + vec3(.16) * pow(di, 24.);
      if (plano) col = base * .72;
    }
    col = mix(col, velo, tipo > 0 ? av : 1.); if (tipo == 0) alfa = av;
  }
  if (tipo > 0) alfa = tipo == 4 ? 1. : uOpaco;
  if (alfa < .004) discard;
  color = vec4(col, alfa);
  if (tHit > 0. && (tipo == 4 || uOpaco > .99)) { vec4 c = projectionMatrix * modelViewMatrix * vec4(vCam + d * tHit, 1.); gl_FragDepth = clamp(.5 * c.z / c.w + .5, 0., 1.); } else gl_FragDepth = .9999;
}`;

const tex3 = (datos, [x, y, z], filtro) => {
  const t = new THREE.Data3DTexture(datos, x, y, z); t.format = THREE.RGFormat; t.type = THREE.UnsignedByteType;
  t.minFilter = t.magFilter = filtro; t.wrapS = t.wrapT = t.wrapR = THREE.ClampToEdgeWrapping; t.unpackAlignment = 1; t.needsUpdate = true; return t;
};

export class Volumen {
  constructor() {
    this.u = Object.fromEntries(Object.entries({
      uVol: null, uBlo: null, uRel: null, uRelOn: false, uRelMarca: true, uLo: new THREE.Vector3(), uHi: new THREE.Vector3(1, 1, 1), uDim: new THREE.Vector3(1, 1, 1), uBDim: new THREE.Vector3(1, 1, 1),
      uA: new THREE.Matrix4(), uNor: new THREE.Matrix3(), uPlano: new THREE.Vector4(), uPlanoOn: false, uHueso: .4, uPiel: .2, uPaso: .0008,
      uHuesoOn: true, uAireOn: false, uCorte: true, uPielModo: 1, uVent: new THREE.Vector2(.2, .6), uOpaco: 1,
      uEtiOn: false, uEti: null, uEtiM: new THREE.Matrix4(), uPal: Array.from({ length: 64 }, () => new THREE.Vector4(0, 0, 0, 0))
    }).map(([k, value]) => [k, { value }]));
    const g = new THREE.BoxGeometry(1, 1, 1).translate(.5, .5, .5);
    this.malla = new THREE.Mesh(g, new THREE.ShaderMaterial({ glslVersion: THREE.GLSL3, vertexShader: VERT, fragmentShader: FRAG, uniforms: this.u, side: THREE.BackSide, transparent: true }));
    this.malla.matrixAutoUpdate = false; this.malla.frustumCulled = false; this.malla.renderOrder = 5; this.malla.visible = false;
    this.inv = new THREE.Matrix4(); this.medio = new THREE.Vector3(.1, .1, .1);
  }
  poner(e) {
    const u = this.u; u.uVol.value?.dispose(); u.uBlo.value?.dispose();
    const [X, Y, Z] = e.dims, m = e.matriz;
    this.sinRelleno(); this.base = e.bloques; this.dims = e.dims; this.dimsB = e.dimsBloques;
    u.uVol.value = tex3(e.rg, e.dims, THREE.LinearFilter); u.uBlo.value = tex3(e.bloques, e.dimsBloques, THREE.NearestFilter);
    u.uVol.value.onUpdate = () => { u.uVol.value.image.data = null; };     // ya está en la placa: libera memoria
    u.uDim.value.set(X, Y, Z); u.uBDim.value.set(...e.dimsBloques);
    // textura → voxel → LPS (mm) → escena (m): x = izquierda, y = arriba, z = adelante
    const T = new THREE.Matrix4().set(X, 0, 0, -.5, 0, Y, 0, -.5, 0, 0, Z, -.5, 0, 0, 0, 1);
    const L = new THREE.Matrix4().set(...m, 0, 0, 0, 1), E = new THREE.Matrix4().set(.001, 0, 0, 0, 0, 0, .001, 0, 0, -.001, 0, 0, 0, 0, 0, 1);
    this.aEscena = E.clone(); const A = E.multiply(L).multiply(T), c = new THREE.Vector3(.5, .5, .5).applyMatrix4(A); const alCentro = new THREE.Matrix4().makeTranslation(-c.x, -c.y, -c.z); A.premultiply(alCentro); this.aEscena.premultiply(alCentro);   // LPS (mm) → escena (m)
    u.uA.value.copy(A); this.inv.copy(A).invert(); u.uNor.value.setFromMatrix4(this.inv).transpose();
    this.malla.matrix.copy(A); this.malla.visible = true;
    // tamaño y ejes: a qué dirección del paciente corresponde cada eje de la textura
    const col = [0, 1, 2].map(i => new THREE.Vector3().setFromMatrixColumn(A, i)); this.ejes = col;
    this.paso = Math.min(...e.mm.map((s, i) => col[i].length() / e.dims[i])); this.radio = col.reduce((a, v) => a + v.lengthSq(), 0) ** .5 / 2;
    u.uLo.value.set(0, 0, 0); u.uHi.value.set(1, 1, 1);
  }
  sinRelleno() { const u = this.u; if (!u.uRelOn.value) return; u.uRelOn.value = false; u.uRel.value?.dispose(); u.uRel.value = null; this.ponerBloques(null); }
  relleno(F, bloques) {
    const u = this.u; u.uRel.value?.dispose(); const t = tex3(F, this.dims, THREE.LinearFilter); t.format = THREE.RedFormat; t.onUpdate = () => { t.image.data = null; };
    u.uRel.value = t; u.uRelOn.value = true; this.ponerBloques(bloques);
  }
  ponerBloques(b) { const d = this.base.slice(); if (b) for (let i = 0; i < b.length; i++) if (b[i]) d[i * 2] = 255; this.u.uBlo.value?.dispose(); this.u.uBlo.value = tex3(d, this.dimsB, THREE.NearestFilter); }
  // plano en espacio del paciente (n·p > d se quita) → textura
  plano(n, d) { const A = this.u.uA.value.elements, c = i => n.x * A[i] + n.y * A[i + 1] + n.z * A[i + 2]; this.u.uPlano.value.set(c(0), c(4), c(8), d - c(12)); }
}
