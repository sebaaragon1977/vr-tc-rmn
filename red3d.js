// Corre en la placa de video (WebGPU) las cuatro redes de TotalSegmentator, que comparten arquitectura (nnU-Net 3D).
// Los datos van en grupos de 4 canales, vóxel por vóxel, y el trabajo se manda en tramos cortos para no trabar la pantalla.
const F = [32, 64, 128, 256, 320, 320], GMAC = 6e9;                        // canales por nivel y tope de cuentas por tramo
const PASO = [[1, 1, 1], [2, 2, 2], [2, 2, 2], [2, 2, 2], [2, 2, 2], [1, 2, 2]];

export async function placa() {
  const a = await navigator.gpu?.requestAdapter({ powerPreference: 'high-performance' }); if (!a) return null;
  const f16 = a.features.has('shader-f16'), L = a.limits;
  const d = await a.requestDevice({ requiredFeatures: f16 ? ['shader-f16'] : [], requiredLimits: { maxStorageBufferBindingSize: L.maxStorageBufferBindingSize, maxBufferSize: L.maxBufferSize } });
  return { d, f16 };
}

export class Red {
  constructor({ d, f16 }, bin, { clases, total }) {
    Object.assign(this, { d, f16, T: f16 ? 'f16' : 'f32', B: f16 ? 2 : 4, clases, total, tubos: new Map(), libres: new Map(), todos: [], pesos: [], z0: [] });
    d.lost.then(i => { this.perdida = i.message || i.reason; });
    let p = 0; const forma = [], f32 = n => { const r = new Float32Array(bin, p, n); p += 4 * n; return r; };
    for (let e = 0; e < 6; e++) forma.push([F[e], e ? F[e - 1] : 1, 3, 3, 3], [F[e], F[e], 3, 3, 3]);
    for (let j = 0; j < 5; j++) { const a = F[5 - j], b = F[4 - j]; forma.push([a, b, ...PASO[5 - j]], [b, 2 * b, 3, 3, 3], [b, b, 3, 3, 3]); }
    forma.push([total, 32, 1, 1, 1]);
    const media = f16 ? Float16Array : Float32Array;
    this.pesos = forma.map(([c, n, ...k], i) => {                           // matrices de 4×4: columna = canal de entrada, fila = canal de salida
      const K = k[0] * k[1] * k[2], e = f32(c), q = new Int8Array(bin, p, c * n * K); p += c * n * K; p += -p & 3;
      const tr = i >= 12 && i < 27 && !((i - 12) % 3), [O, I] = tr ? [n, c] : [c, n], O4 = Math.ceil(O / 4), I4 = Math.ceil(I / 4), w = new media(O4 * K * I4 * 16);
      let m = 0; for (let a = 0; a < c; a++) for (let b = 0; b < n; b++) { const o = tr ? b : a, l = tr ? a : b, base = (l >> 2) * 16 + (l & 3) * 4 + (o & 3), g = (o >> 2) * K; for (let x = 0; x < K; x++) w[(g + x) * I4 * 16 + base] = q[m++] * e[a]; }
      return this.buf(w);
    });
    this.normas = []; for (let i = 0; i < 27; i++) if (i < 12 || (i - 12) % 3) { const c = forma[i][0]; this.normas[i] = this.buf(new Float32Array([...f32(c), ...f32(c)])); }
    this.sesgos = []; for (let j = 0; j < 5; j++) this.sesgos.push(this.buf(new Float32Array(f32(F[4 - j])))); const s = new Float32Array(Math.ceil(total / 4) * 4); s.set(f32(total)); this.sesgos.push(this.buf(s));
  }
  buf(a) { const b = this.d.createBuffer({ size: a.byteLength, usage: GPUBufferUsage.STORAGE, mappedAtCreation: true }); new a.constructor(b.getMappedRange()).set(a); b.unmap(); this.todos.push(b); return b; }
  tomar(n) { const l = this.libres.get(n); if (l?.length) return l.pop(); const b = this.d.createBuffer({ size: n, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST | GPUBufferUsage.COPY_SRC }); this.todos.push(b); return b; }
  soltar(t) { const b = t.b ?? t, l = this.libres.get(b.size) ?? []; l.push(b); this.libres.set(b.size, l); }
  tensor(c, z, y, x) { return { c, z, y, x, b: this.tomar(c * z * y * x * this.B) }; }
  cerrar() { this.todos.forEach(b => b.destroy()); this.todos = []; }

  // capas: número de grupos en z que cubre el cálculo; costo: cuentas totales
  async correr(codigo, bufs, [gx, gy, gz], [ax, ay, az], costo) {
    let t = this.tubos.get(codigo); const d = this.d;
    if (!t) { t = await d.createComputePipelineAsync({ layout: 'auto', compute: { module: d.createShaderModule({ code: (this.f16 ? 'enable f16;\n' : '') + `alias T=${this.T};alias V=vec4<T>;alias M=mat4x4<T>;\n@group(0)@binding(0)var<uniform> z0:vec4u;\n` + codigo.replace('WG', `@compute @workgroup_size(${ax},${ay},${az})`) }), entryPoint: 'main' } }); this.tubos.set(codigo, t); }
    const nz = Math.ceil(gz / az), tramo = Math.max(1, Math.ceil(nz / Math.max(1, Math.ceil(costo / GMAC))));
    for (let z = 0; z < nz; z += tramo) {
      const u = this.z0[z * az] ??= (() => { const b = d.createBuffer({ size: 16, usage: GPUBufferUsage.UNIFORM, mappedAtCreation: true }); new Uint32Array(b.getMappedRange()).set([z * az]); b.unmap(); this.todos.push(b); return b; })();
      const g = d.createBindGroup({ layout: t.getBindGroupLayout(0), entries: [u, ...bufs].map((b, binding) => ({ binding, resource: { buffer: b.b ?? b } })) });
      const e = d.createCommandEncoder(), c = e.beginComputePass(); c.setPipeline(t); c.setBindGroup(0, g); c.dispatchWorkgroups(Math.ceil(gx / ax), Math.ceil(gy / ay), Math.min(tramo, nz - z)); c.end(); d.queue.submit([e.finish()]);
      this.carga = (this.carga || 0) + costo / Math.ceil(nz / tramo); if (this.carga > GMAC) { this.carga = 0; await d.queue.onSubmittedWorkDone(); if (this.perdida) throw new Error('device lost: ' + this.perdida); }
    }
  }
  async conv(i, a, c, s = [1, 1, 1], b = null) {
    const o = this.tensor(c, ...['z', 'y', 'x'].map((k, j) => Math.ceil(a[k] / s[j]))), O = c / 4, A = Math.ceil(a.c / 4), I = A + (b ? b.c / 4 : 0);
    const suma = (n, N, d) => `for(var i=0u;i<${N}u;i++){r+=W[w+${d}u+i]*${n}[v*${N}u+i];}`;
    await this.correr(`@group(0)@binding(1)var<storage,read_write> R:array<V>;@group(0)@binding(2)var<storage> W:array<M>;@group(0)@binding(3)var<storage> A:array<V>;${b ? '@group(0)@binding(4)var<storage> B:array<V>;' : ''}
WG fn main(@builtin(global_invocation_id) g:vec3u){let h=g.z+z0.x;let o=h%${O}u;let p=vec3u(g.xy,h/${O}u);if(p.x>=${o.x}u||p.y>=${o.y}u||p.z>=${o.z}u){return;}
var r=V();let q=vec3i(p*vec3u(${s[2]},${s[1]},${s[0]}))-1;
for(var k=0;k<3;k++){let z=q.z+k;if(z<0||z>=${a.z}){continue;}for(var j=0;j<3;j++){let y=q.y+j;if(y<0||y>=${a.y}){continue;}for(var l=0;l<3;l++){let x=q.x+l;if(x<0||x>=${a.x}){continue;}
let v=u32((z*${a.y}+y)*${a.x}+x);let w=(o*27u+u32((k*3+j)*3+l))*${I}u;${suma('A', A, 0)}${b ? suma('B', b.c / 4, A) : ''}}}}
R[((p.z*${o.y}u+p.y)*${o.x}u+p.x)*${O}u+o]=r;}`, [o, this.pesos[i], a, ...(b ? [b] : [])], [o.x, o.y, o.z * O], [4, 4, 4], o.x * o.y * o.z * c * 27 * I * 4);
    await this.norma(o, this.normas[i]); return o;
  }
  async norma(t, w) {                                                       // normalización por canal + LeakyReLU, en el lugar
    const C = t.c / 4, n = t.z * t.y, p = this.tomar(C * n * 32), m = this.tomar(C * 32), N = n * t.x;
    await this.correr(`@group(0)@binding(1)var<storage,read_write> P:array<vec4f>;@group(0)@binding(2)var<storage> A:array<V>;
WG fn main(@builtin(global_invocation_id) g:vec3u){let z=g.z+z0.x;if(g.x>=${C}u||g.y>=${t.y}u||z>=${t.z}u){return;}let f=z*${t.y}u+g.y;var s=vec4f();var q=vec4f();
for(var x=0u;x<${t.x}u;x++){let v=vec4f(A[(f*${t.x}u+x)*${C}u+g.x]);s+=v;q+=v*v;}let i=(g.x*${n}u+f)*2u;P[i]=s;P[i+1u]=q;}`, [p, t], [C, t.y, t.z], [8, 8, 1], N * C);
    await this.correr(`@group(0)@binding(1)var<storage,read_write> E:array<vec4f>;@group(0)@binding(2)var<storage> P:array<vec4f>;@group(0)@binding(3)var<storage> W:array<vec4f>;
WG fn main(@builtin(global_invocation_id) g:vec3u){if(g.x>=${C}u||z0.x>0u){return;}var s=vec4f();var q=vec4f();
for(var z=0u;z<${t.z}u;z++){var a=vec4f();var b=vec4f();for(var y=0u;y<${t.y}u;y++){let i=(g.x*${n}u+z*${t.y}u+y)*2u;a+=P[i];b+=P[i+1u];}s+=a;q+=b;}
let m=s/${N}.;let e=W[g.x]*inverseSqrt(max(q/${N}.-m*m,vec4f())+1e-5);E[g.x*2u]=e;E[g.x*2u+1u]=W[g.x+${C}u]-m*e;}`, [m, p, w], [C, 1, 1], [8, 1, 1], C * n);
    await this.correr(`@group(0)@binding(1)var<storage,read_write> A:array<V>;@group(0)@binding(2)var<storage> E:array<vec4f>;
WG fn main(@builtin(global_invocation_id) g:vec3u){let z=g.z+z0.x;if(g.x>=${t.x * C}u||g.y>=${t.y}u||z>=${t.z}u){return;}let i=(z*${t.y}u+g.y)*${t.x * C}u+g.x;let c=(g.x%${C}u)*2u;
let v=vec4f(A[i])*E[c]+E[c+1u];A[i]=V(select(v,v*.01,v<vec4f()));}`, [t, m], [t.x * C, t.y, t.z], [64, 1, 1], N * C);
    this.soltar(p); this.soltar(m);
  }
  async subir(j, a) {                                                       // convolución transpuesta con núcleo igual al paso
    const k = PASO[5 - j], c = F[4 - j], o = this.tensor(c, a.z * k[0], a.y * k[1], a.x * k[2]), O = c / 4, I = a.c / 4;
    await this.correr(`@group(0)@binding(1)var<storage,read_write> R:array<V>;@group(0)@binding(2)var<storage> W:array<M>;@group(0)@binding(3)var<storage> A:array<V>;@group(0)@binding(4)var<storage> S:array<vec4f>;
WG fn main(@builtin(global_invocation_id) g:vec3u){let h=g.z+z0.x;let o=h%${O}u;let p=vec3u(g.xy,h/${O}u);if(p.x>=${o.x}u||p.y>=${o.y}u||p.z>=${o.z}u){return;}
let k=vec3u(${k[2]},${k[1]},${k[0]});let e=p/k;let f=p%k;let v=((e.z*${a.y}u+e.y)*${a.x}u+e.x)*${I}u;let w=(o*${k[0] * k[1] * k[2]}u+(f.z*${k[1]}u+f.y)*${k[2]}u+f.x)*${I}u;
var r=V(S[o]);for(var i=0u;i<${I}u;i++){r+=W[w+i]*A[v+i];}R[((p.z*${o.y}u+p.y)*${o.x}u+p.x)*${O}u+o]=r;}`, [o, this.pesos[12 + 3 * j], a, this.sesgos[j]], [o.x, o.y, o.z * O], [4, 4, 4], o.x * o.y * o.z * c * a.c);
    return o;
  }
  // x: vóxeles (z, y, x) ya normalizados. Devuelve [máximo de las otras clases, clases pedidas] × z × y × x
  async evaluar(x, [z, y, X]) {
    const d = this.d, n = z * y * X, K = this.clases.length + 1, G = Math.ceil(this.total / 4); d.pushErrorScope('out-of-memory'); d.pushErrorScope('validation'); this.carga = 0;
    let a = this.tensor(4, z, y, X); { const v = new (this.f16 ? Float16Array : Float32Array)(4 * n); for (let i = 0; i < n; i++) v[4 * i] = x[i]; d.queue.writeBuffer(a.b, 0, v); }
    const salto = [];
    for (let e = 0; e < 6; e++) for (let c = 0; c < 2; c++) { const o = await this.conv(2 * e + c, a, F[e], c ? undefined : PASO[e]); if (c || !e) this.soltar(a); a = o; if (c && e < 5) salto.push(o); }
    for (let j = 0; j < 5; j++) { const u = await this.subir(j, a); this.soltar(a); const s = salto.pop(), o = await this.conv(13 + 3 * j, u, F[4 - j], undefined, s); this.soltar(u); this.soltar(s); a = await this.conv(14 + 3 * j, o, F[4 - j]); this.soltar(o); }
    const r = this.tomar(4 * n * K), si = this.clases.map(c => [c].flat()), no = [...Array(this.total).keys()].filter(i => !si.flat().includes(i)), l = i => `L[${i >> 2}][${i & 3}]`, mayor = g => g.map(l).reduce((a, b) => `max(${a},${b})`);   // cada clase pedida puede ser un grupo
    await this.correr(`@group(0)@binding(1)var<storage,read_write> R:array<f32>;@group(0)@binding(2)var<storage> W:array<M>;@group(0)@binding(3)var<storage> A:array<V>;@group(0)@binding(4)var<storage> S:array<vec4f>;
WG fn main(@builtin(global_invocation_id) g:vec3u){let z=g.z+z0.x;if(g.x>=${X}u||g.y>=${y}u||z>=${z}u){return;}let v=(z*${y}u+g.y)*${X}u+g.x;var L:array<vec4f,${G}>;
for(var o=0u;o<${G}u;o++){var r=vec4f();for(var i=0u;i<8u;i++){r+=vec4f(W[o*8u+i]*A[v*8u+i]);}L[o]=r+S[o];}
R[v]=${mayor(no)};${si.map((c, i) => `R[v+${(i + 1) * n}u]=${mayor(c)};`).join('')}}`, [r, this.pesos[27], a, this.sesgos[5]], [X, y, z], [4, 4, 4], n * 32 * this.total);
    this.soltar(a); const s = d.createBuffer({ size: r.size, usage: GPUBufferUsage.COPY_DST | GPUBufferUsage.MAP_READ }), e = d.createCommandEncoder(); e.copyBufferToBuffer(r, 0, s, 0, r.size); d.queue.submit([e.finish()]);
    for (let i = 0; i < 2; i++) { const x = await d.popErrorScope(); if (x) { s.destroy(); throw new Error((x instanceof GPUOutOfMemoryError ? 'out of memory: ' : 'WebGPU: ') + x.message); } }
    await s.mapAsync(GPUMapMode.READ); if (this.perdida) throw new Error('device lost: ' + this.perdida); const o = new Float32Array(s.getMappedRange()).slice(); s.destroy(); this.soltar(r); return o;
  }
}
