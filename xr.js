// VR y realidad mixta: agarrar, escalar, recortar y menú, con controles o con las manos.
import * as THREE from 'three';
const v = () => new THREE.Vector3(), M4 = () => new THREE.Matrix4();

export function iniciarXR(A, { estado, boton, botonAR, nota }) {
  const { renderer, scene, grupo, vol, plano, mango, asas, caja, CENTRO } = A;
  const PISO = new THREE.GridHelper(4, 16, 0x36525a, 0x233d44); PISO.visible = false; scene.add(PISO);
  // Realidad aumentada: la sesión siempre deja pasar las cámaras; este fondo opaco las tapa cuando está apagada.
  // Así se prende y se apaga sin salir del visor (WebXR no permite cambiar de modo en una sesión abierta).
  const FONDO = new THREE.Mesh(new THREE.SphereGeometry(10, 24, 16), new THREE.MeshBasicMaterial({ color: 0x15262b, side: THREE.BackSide, depthWrite: false, depthTest: false })); FONDO.renderOrder = -1000; FONDO.frustumCulled = false; FONDO.visible = false; scene.add(FONDO);
  let puedeAR = false, ar = false;
  const ponerAR = v => { ar = v && puedeAR; const en = renderer.xr.isPresenting; FONDO.visible = en && puedeAR && !ar; PISO.visible = en && !ar; };
  A.acc.ar = () => ponerAR(!ar);

  // ---------- Menú ----------
  const W = 720, H = 1054, lienzo = document.createElement('canvas'); lienzo.width = W; lienzo.height = H;
  const g = lienzo.getContext('2d'), tex = new THREE.CanvasTexture(lienzo); tex.colorSpace = THREE.SRGBColorSpace;
  const menu = new THREE.Mesh(new THREE.PlaneGeometry(.36, .527), new THREE.MeshBasicMaterial({ map: tex, toneMapped: false })); menu.visible = false; scene.add(menu);
  const ct = () => A.estudio?.modalidad === 'CT';
  const armar = l => l.map(([t, on, acc, hab = () => true, arg, color], i, l) => ({ t, on, acc, hab, arg, color, x: 24 + (i % 2) * 342, y: 132 + (i / 2 | 0) * 90, w: i === l.length - 1 && i % 2 === 0 ? 672 : 330, h: 80 }));
  const conSeg = () => A.seg.grupos.length > 0;
  const PRINCIPAL = armar([
    [() => 'Hueso', () => A.ver.hueso && ct(), 'hueso', ct], [() => A.textoPiel(), () => A.ver.piel > 0, 'piel'],
    [() => 'Vías aéreas', () => A.ver.aire && ct(), 'aire', ct], [() => 'Imagen en el corte', () => A.ver.corte, 'corte'],
    [() => 'Hueso: menos umbral', () => false, 'umbral', ct, -50], [() => 'Hueso: más umbral', () => false, 'umbral', ct, 50],
    [() => 'Huecos: cerrar menos', () => false, 'relleno', ct, -1], [() => 'Huecos: cerrar más', () => A.ver.relleno > 0 && ct(), 'relleno', ct, 1],
    [() => 'Plano de corte', () => plano.visible, 'plano'], [() => 'Cortar con la mano', () => A.seguirMano, 'mano'],
    [() => 'Invertir lado', () => false, 'invertir'], [() => 'Tamaño real', () => Math.abs(grupo.scale.x - 1) < .005, 'real'],
    [() => 'Alejar', () => false, 'zoom', () => grupo.scale.x > .401, -1], [() => 'Acercar', () => false, 'zoom', () => grupo.scale.x < 7.99, 1],
    [() => 'Otro estudio', () => false, 'siguiente'], [() => 'Volver a empezar', () => false, 'reset'],
    [() => 'Estructuras', () => false, 'pagina', conSeg, 1], [() => 'Cirugía virtual', () => false, 'pagina', () => A.cirugia.hay(), 99], [() => `Hueso al ${Math.round(A.ver.opaco * 100)} %`, () => A.ver.opaco < 1, 'opaco'],
    [() => puedeAR ? `Realidad aumentada: ${ar ? 'prendida' : 'apagada'}` : 'Realidad aumentada: no disponible', () => ar, 'ar', () => puedeAR]
  ]);
  // segunda página: una tecla por estructura
  let pagina = 0, BOT = PRINCIPAL, deCab = null, SEGUNDA = [], CIRUGIA = [];
  A.acc.pagina = n => { pagina = n; };
  function elegirPagina() {
    if (deCab !== A.seg.cab) { deCab = A.seg.cab; pagina = 0; const N = 15, G = A.seg.grupos, hojas = Math.max(1, Math.ceil(G.length / N)); SEGUNDA = Array.from({ length: hojas }, (_, h) => armar([[() => 'Volver al menú', () => false, 'pagina', undefined, 0], [() => 'Solo drenaje frontal', () => false, 'soloDrenaje'], [() => 'Senos sólidos', () => A.seg.solido, 'solido'], [() => 'Nombres', () => A.seg.nombres, 'nombres'], ...(hojas > 1 ? [[() => 'Más estructuras', () => false, 'pagina', undefined, (h + 1) % hojas + 1]] : []),
      ...G.slice(h * N, h * N + N).map((g, j) => [g, h * N + j]).map(([g, i]) => [() => g.nombre + (g.estimada ? ' *' : g.dudoso ? ' (dudoso)' : ''), () => g.ver, 'grupo', undefined, i, g.color])])); }
    if (pagina === 99 && A.cirugia.hay()) {
      if (CIRUGIA.de !== A.cirugia.lados) { CIRUGIA = armar([[() => 'Volver al menú', () => false, 'pagina', undefined, 0], [() => 'Cerrar todo', () => false, 'cirugiaCerrar'], ...['der', 'izq'].flatMap(k => (A.cirugia.lados[k]?.celdas || []).slice(0, 9).map(e => [() => `${e.nombre.replace(/, lado .*$/, '')} ${k}.`, () => A.cirugia.lados[k]?.abiertas.has(e.clave), 'cirugia', undefined, e.clave, '#' + e.color]))]); CIRUGIA.de = A.cirugia.lados; }
      BOT = CIRUGIA; return;
    }
    BOT = pagina ? SEGUNDA[pagina - 1] || PRINCIPAL : PRINCIPAL;
  }
  let encima = -1, ultimo = '';
  function dibujar() {
    elegirPagina();
    const enCir = pagina === 99 && A.cirugia.hay(), res = k => A.cirugia.lados[k] ? `${k === 'der' ? 'Der' : 'Izq'}. ${A.cirugia.texto(k).replace('Punto más estrecho: ', '').replace(' Elegí qué abrir.', '')}` : '';
    const cab = enCir ? 'Cirugía virtual: punto más estrecho' : A.cargando ? document.getElementById('estado').textContent : A.estudio?.nombre || '', sub = enCir ? [res('der'), res('izq')].filter(Boolean).join('   ') : `${ct() ? `Hueso ${A.ver.huesoHU} UH · ${A.calculando ? 'Calculando' : A.ver.relleno ? `Huecos ${String(A.ver.relleno).replace('.', ',')} mm` : 'Huecos sin cerrar'} · ` : ''}Escala ${Math.round(grupo.scale.x * 100)} %`;
    const k = pagina + cab + sub + encima + BOT.map(b => b.t() + b.on() + b.hab()).join(); if (k === ultimo) return; ultimo = k;
    g.fillStyle = '#1d3238'; g.fillRect(0, 0, W, H); g.textAlign = 'left'; g.fillStyle = '#eef5f4'; g.font = '700 32px system-ui'; g.fillText(cab, 28, 56, W - 56); g.fillStyle = '#a9c0c3'; g.font = '26px system-ui'; g.fillText(sub, 28, 98, W - 56);
    g.textAlign = 'center'; g.textBaseline = 'middle'; g.font = '600 28px system-ui';
    BOT.forEach((b, i) => { const on = b.on(), h = b.hab(); g.globalAlpha = h ? 1 : .4; g.fillStyle = on ? '#eef5f4' : i === encima ? '#3f646d' : '#294349'; g.beginPath(); g.roundRect(b.x, b.y, b.w, b.h, 14); g.fill(); if (i === encima) { g.lineWidth = 5; g.strokeStyle = '#f2b13c'; g.stroke(); } g.fillStyle = on ? '#15262b' : '#eef5f4'; if (b.color) { g.fillStyle = b.color; g.beginPath(); g.arc(b.x + 26, b.y + b.h / 2, 11, 0, 7); g.fill(); g.lineWidth = 2; g.strokeStyle = '#0008'; g.stroke(); g.fillStyle = on ? '#15262b' : '#eef5f4'; } g.fillText(b.t(), b.x + b.w / 2 + (b.color ? 14 : 0), b.y + b.h / 2, b.w - (b.color ? 62 : 20)); });
    g.globalAlpha = 1; g.textBaseline = 'alphabetic'; tex.needsUpdate = true;
  }

  // ---------- Manos y controles ----------
  const rayoG = new THREE.BufferGeometry().setFromPoints([v(), new THREE.Vector3(0, 0, -1)]);
  const F = [0, 1].map(i => {
    const c = renderer.xr.getController(i), grip = renderer.xr.getControllerGrip(i), mano = renderer.xr.getHand(i); scene.add(c, grip, mano);
    const rayo = new THREE.Line(rayoG, new THREE.LineBasicMaterial({ color: 0xeef5f4, transparent: true, opacity: .6 })); c.add(rayo);
    const punto = new THREE.Mesh(new THREE.SphereGeometry(.005, 12, 8), new THREE.MeshBasicMaterial({ color: 0xf2b13c })); scene.add(punto); punto.visible = false;
    const cuerpo = new THREE.Mesh(new THREE.CapsuleGeometry(.016, .08, 4, 12).rotateX(Math.PI / 2), new THREE.MeshStandardMaterial({ color: 0xa9c0c3 })); grip.add(cuerpo);
    const dedos = new THREE.InstancedMesh(new THREE.SphereGeometry(1, 10, 8), new THREE.MeshStandardMaterial({ color: 0xd9e6e5, roughness: .7 }), 25); dedos.frustumCulled = false; dedos.visible = false; scene.add(dedos);
    const f = { i, c, grip, mano, rayo, punto, cuerpo, dedos, src: null, pose: M4(), ok: false, agarre: null, dist: .6 };
    c.addEventListener('connected', e => { f.src = e.data; }); c.addEventListener('disconnected', () => { soltar(f); f.src = null; f.ok = false; dedos.visible = punto.visible = false; });
    c.addEventListener('selectstart', () => empezar(f)); c.addEventListener('selectend', () => soltar(f));
    c.addEventListener('squeezestart', () => empezar(f, true)); c.addEventListener('squeezeend', () => soltar(f));
    return f;
  });
  const uno = new THREE.Vector3(1, 1, 1), t1 = v(), t2 = v(), q1 = new THREE.Quaternion(), m1 = M4();

  // pose de agarre: entre pulgar e índice con la orientación de la muñeca, o el control
  function pose(f) {
    f.ok = false; if (!f.src) return;
    const j = f.src.hand ? f.mano.joints : null;
    f.cuerpo.visible = !f.src.hand; f.dedos.visible = false;
    if (j && j.wrist?.visible && j['thumb-tip'] && j['index-finger-tip']) {
      t1.setFromMatrixPosition(j['thumb-tip'].matrixWorld).add(t2.setFromMatrixPosition(j['index-finger-tip'].matrixWorld)).multiplyScalar(.5);
      f.pose.compose(t1, q1.setFromRotationMatrix(j.wrist.matrixWorld), uno); f.ok = true;
      let n = 0; for (const k in j) { const o = j[k]; if (o.jointRadius === undefined || n >= 25) continue; f.dedos.setMatrixAt(n++, m1.makeScale(o.jointRadius, o.jointRadius, o.jointRadius).premultiply(o.matrixWorld)); } f.dedos.count = n; f.dedos.instanceMatrix.needsUpdate = true; f.dedos.visible = true;
    } else if (!f.src.hand && f.c.visible) { f.pose.copy(f.c.matrixWorld); f.ok = true; }
    f.o = t1.setFromMatrixPosition(f.c.matrixWorld).clone(); f.d = new THREE.Vector3(0, 0, -1).transformDirection(f.c.matrixWorld); f.p = v().setFromMatrixPosition(f.pose);
  }
  const ray = new THREE.Raycaster();
  // A qué apunta: menú > esferas > cabeza. Cerca se agarra directo; lejos, con el rayo.
  function apuntar(f) {
    if (!f.ok) return null;
    ray.set(f.o, f.d); const hm = f.c.visible && menu.visible && ray.intersectObject(menu, false)[0];
    if (hm) { const x = hm.uv.x * W, y = (1 - hm.uv.y) * H, b = BOT.findIndex(b => x >= b.x && x <= b.x + b.w && y >= b.y && y <= b.y + b.h); return { tipo: 'menu', b, t: hm.distance }; }
    const cand = [...(caja.visible ? asas : []), ...(plano.visible ? [mango] : [])]; let mejor = null, best = 1;
    for (const o of cand) {
      const p = o.getWorldPosition(v()), cerca = p.distanceTo(f.p) / .045, t = p.clone().sub(f.o).dot(f.d);
      const lejos = f.c.visible && t > .05 ? p.distanceTo(f.o.clone().addScaledVector(f.d, t)) / (.014 + .02 * t) : 9, s = Math.min(cerca, lejos + .01);
      if (s < best) { best = s; mejor = { tipo: o === mango ? 'plano' : 'asa', o, t: cerca <= lejos ? 0 : t }; }
    }
    if (mejor) return mejor;
    const inv = m1.copy(vol.malla.matrixWorld).invert().clone(), lo = vol.u.uLo.value, hi = vol.u.uHi.value, dentro = f.p.clone().applyMatrix4(inv), mg = .08;
    if ([0, 1, 2].every(i => dentro.getComponent(i) > lo.getComponent(i) - mg && dentro.getComponent(i) < hi.getComponent(i) + mg)) return { tipo: 'cabeza', t: 0 };
    if (!f.c.visible) return null;
    const r = new THREE.Ray(f.o.clone(), f.d.clone()).applyMatrix4(inv), h = r.intersectBox(new THREE.Box3(lo, hi), v());
    return h ? { tipo: 'cabeza', t: h.applyMatrix4(vol.malla.matrixWorld).distanceTo(f.o) } : null;
  }
  function empezar(f, soloMover) {
    pose(f); if (!f.ok || A.cargando) return;
    if (A.seguirMano && f.src.handedness !== 'left') { const a = apuntar(f); if (a?.tipo !== 'menu') { A.seguirMano = false; A.pintar(); vibrar(f, .5); return; } }
    const a = soloMover ? { tipo: 'cabeza' } : apuntar(f); if (!a) return;
    if (a.tipo === 'menu') { const b = BOT[a.b]; if (b && b.hab()) { A.acc[b.acc](b.arg); vibrar(f, .4); } return; }
    vibrar(f, .25); f.agarre = a; f.base = f.pose.clone().invert();
    if (a.tipo === 'plano') { A.seguirMano = false; f.off = f.base.clone().multiply(plano.matrixWorld); }
    if (a.tipo === 'asa') { const u = vol.u, { eje, lado } = a.o.userData; f.v0 = (lado ? u.uHi : u.uLo).value.getComponent(eje); f.p0 = f.p.clone(); }
    if (a.tipo === 'cabeza') anclar();
  }
  // Rehace las referencias cuando cambia la cantidad de manos que sostienen la cabeza
  let par = null;
  function anclar() {
    const t = F.filter(f => f.agarre?.tipo === 'cabeza'); par = null; grupo.updateMatrixWorld();
    if (t.length === 1) t[0].off = t[0].pose.clone().invert().multiply(grupo.matrixWorld);
    if (t.length === 2) par = { base: marcoPar(t).invert().multiply(grupo.matrixWorld) };
  }
  function marcoPar([a, b]) {
    const x = b.p.clone().sub(a.p), s = Math.max(.02, x.length()); x.normalize();
    const ya = new THREE.Vector3(0, 1, 0).transformDirection(a.pose).add(new THREE.Vector3(0, 1, 0).transformDirection(b.pose)); let z = x.clone().cross(ya); if (z.lengthSq() < 1e-4) z = x.clone().cross(new THREE.Vector3(0, 0, 1)); z.normalize(); const y = z.clone().cross(x);
    return M4().makeBasis(x.multiplyScalar(s), y.multiplyScalar(s), z.multiplyScalar(s)).setPosition(a.p.clone().add(b.p).multiplyScalar(.5));
  }
  function soltar(f) { if (!f.agarre) return; const h = f.agarre.tipo === 'cabeza'; f.agarre = null; if (h) anclar(); }
  const vibrar = (f, k) => f.src?.gamepad?.hapticActuators?.[0]?.pulse?.(k, 40);
  const local = m => m.premultiply(m1.copy(grupo.matrixWorld).invert());
  function escalar(s, c) {
    const e = THREE.MathUtils.clamp(grupo.scale.x * s, .4, 8), k = e / grupo.scale.x; grupo.position.sub(c).multiplyScalar(k).add(c); grupo.scale.setScalar(e);
  }

  // Botones del menú: agranda alrededor del centro de lo que quedó visible después del recorte
  A.zoomXR = d => { vol.malla.updateWorldMatrix(true, false); escalar(1.25 ** d, vol.u.uLo.value.clone().add(vol.u.uHi.value).multiplyScalar(.5).applyMatrix4(vol.malla.matrixWorld)); grupo.updateMatrixWorld(); if (par || F.some(f => f.agarre?.tipo === 'cabeza')) anclar(); };
  A.ubicar = () => {                                                       // frente a la persona, a la altura del pecho
    const cam = renderer.xr.getCamera(), p = v().setFromMatrixPosition(cam.matrixWorld), d = new THREE.Vector3(0, 0, -1).transformDirection(cam.matrixWorld); d.y = 0; d.normalize();
    grupo.position.copy(p).addScaledVector(d, .55); grupo.position.y = p.y - .22; grupo.quaternion.setFromUnitVectors(new THREE.Vector3(0, 0, 1), d.clone().negate()); if (Math.abs(d.z - 1) < 1e-3) grupo.quaternion.set(0, 1, 0, 0);
    const lado = new THREE.Vector3(-d.z, 0, d.x); menu.position.copy(p).addScaledVector(d, .55).addScaledVector(lado, -.46); menu.position.y = p.y - .2; menu.lookAt(p.x, p.y - .08, p.z); menu.visible = true;
  };
  let colocar = 0, media = .012, espera = 0;
  function cuadro(dt) {
    if (FONDO.visible) FONDO.position.setFromMatrixPosition(renderer.xr.getCamera().matrixWorld);
    if (colocar > 0 && --colocar === 0) A.ubicar();
    scene.updateMatrixWorld(); F.forEach(pose); encima = -1;
    const t = F.filter(f => f.agarre?.tipo === 'cabeza' && f.ok); let nuevo = null;
    if (t.length === 2 && par) nuevo = marcoPar(t).multiply(par.base); else if (t.length === 1 && F.filter(f => f.agarre?.tipo === 'cabeza').length === 1) nuevo = t[0].pose.clone().multiply(t[0].off);
    if (nuevo) { nuevo.decompose(grupo.position, grupo.quaternion, grupo.scale); const s = THREE.MathUtils.clamp(grupo.scale.x, .4, 8); grupo.scale.setScalar(s); grupo.updateMatrixWorld(); }
    for (const f of F) {
      const a = f.agarre; f.rayo.visible = false; f.punto.visible = false; if (!f.ok) continue;
      if (a?.tipo === 'plano') { local(f.pose.clone().multiply(f.off)).decompose(plano.position, plano.quaternion, t1); A.aplicarPlano(); }
      else if (a?.tipo === 'asa') {
        const { eje, lado } = a.o.userData, e = v().setFromMatrixColumn(vol.malla.matrixWorld, eje); A.lim(eje, lado, f.v0 + f.p.clone().sub(f.p0).dot(e) / e.lengthSq());
      } else if (!a) {
        const h = apuntar(f); if (h?.tipo === 'menu' && h.b >= 0) encima = h.b;
        for (const o of [...asas, mango]) if (h?.o === o) o.userData.luz = 1;
        if (h && h.t > 0 && f.c.visible) { f.rayo.visible = true; f.rayo.scale.z = h.t; f.punto.visible = true; f.punto.position.copy(f.o).addScaledVector(f.d, h.t); }
        else if (!f.src.hand) { f.rayo.visible = true; f.rayo.scale.z = .12; }
      }
      const ejes = f.src.gamepad?.axes, y = ejes?.length > 3 ? ejes[3] : 0; if (!f.src.hand && Math.abs(y) > .2) { escalar(Math.exp(-y * dt * 1.2), grupo.position.clone()); if (t.length) anclar(); }
    }
    for (const o of [...asas, mango]) { const s = o.userData.luz ? 1.6 : 1; o.scale.setScalar(s / Math.max(.8, grupo.scale.x)); o.material.emissive.setHex(o.userData.luz ? 0x8a5a00 : 0); o.userData.luz = 0; }
    if (A.seguirMano) {                                                     // la palma (o el control de canto) es la hoja
      const f = F.find(f => f.ok && f.src.handedness === 'right') || F.find(f => f.ok);
      if (f) { const giro = f.src.hand ? new THREE.Matrix4().makeRotationX(Math.PI / 2) : new THREE.Matrix4().makeRotationY(Math.PI / 2); local(f.pose.clone().multiply(giro)).decompose(plano.position, plano.quaternion, t1);
        const n = new THREE.Vector3(0, 0, 1).applyQuaternion(plano.quaternion), d = -n.dot(plano.position); if (!A.signoMano || Math.abs(d) > .6 * vol.radio) A.signoMano = d > 0 ? -1 : 1;   // desde afuera siempre conserva la cabeza
        if (A.signoMano < 0) plano.quaternion.multiply(q1.set(0, 1, 0, 0)); A.aplicarPlano(); }
    }
    plano.scale.setScalar(1 / Math.max(.8, grupo.scale.x) ** .5); dibujar();
    // calidad automática: si no llega a los cuadros, muestrea más grueso
    media = media * .95 + dt * .05; if ((espera += dt) > .7) { espera = 0; const u = vol.u.uPaso, min = vol.paso * 1.1, max = vol.paso * 3.5; if (media > .0165) u.value = Math.min(max, u.value * 1.2); else if (media < .0145) u.value = Math.max(min, u.value * .95); }
  }

  let hayAR = false;
  async function entrar(conAR) {
    try {
      const op = { optionalFeatures: ['local-floor', 'hand-tracking'] }; let s;
      try { s = await navigator.xr.requestSession(hayAR ? 'immersive-ar' : 'immersive-vr', op); puedeAR = hayAR && s.environmentBlendMode !== 'opaque'; }
      catch (e) { if (!hayAR || conAR) throw e; s = await navigator.xr.requestSession('immersive-vr', op); puedeAR = false; }
      renderer.xr.setFramebufferScaleFactor(A.CASCO ? .75 : 1); renderer.xr.setReferenceSpaceType('local-floor');
      const antes = [grupo.position.clone(), grupo.quaternion.clone(), grupo.scale.clone()];
      s.addEventListener('end', () => {
        F.forEach(f => { f.agarre = null; f.punto.visible = f.dedos.visible = false; }); par = null; A.seguirMano = false; menu.visible = PISO.visible = FONDO.visible = false; ar = false;
        grupo.position.copy(antes[0]); grupo.quaternion.copy(antes[1]); grupo.scale.copy(antes[2]); plano.scale.setScalar(1); [...asas, mango].forEach(o => o.scale.setScalar(1)); vol.u.uPaso.value = vol.paso; A.pintar(); dispatchEvent(new Event('resize'));
      });
      await renderer.xr.setSession(s); ponerAR(conAR); renderer.xr.setFoveation(1); colocar = 20; vol.u.uPaso.value = vol.paso * 1.5;
    } catch (e) { console.error(e); estado('No se pudo iniciar: ' + e.message, true); }
  }
  boton.onclick = () => entrar(false); botonAR.onclick = () => entrar(true);
  (async () => {
    const ok = async m => { try { return !!(await navigator.xr?.isSessionSupported(m)); } catch { return false; } };
    hayAR = await ok('immersive-ar'); const vr = hayAR || await ok('immersive-vr'); boton.disabled = !vr; botonAR.hidden = !hayAR;
    nota.textContent = vr ? 'Ponete el casco y tocá el botón. Podés usar los controles o las manos.' + (hayAR ? ' Adentro, el menú prende y apaga la realidad aumentada.' : '') : 'Para verlo en VR, abrí esta página desde el navegador del Oculus.';
  })();
  Object.assign(A, { xrF: F, xrMenu: menu, xrBot: () => BOT });
  return { cuadro };
}
