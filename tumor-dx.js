// Diagnósticos diferenciales a partir de lo medido en segmentacion/tumor.py y de pocos datos clínicos.
// Son reglas escritas a mano sobre signos publicados: ordenan qué pensar, no dan probabilidades ni reemplazan la biopsia.
export const FUENTES = {
  mal: ['Kawaguchi 2017, tumores malignos', 'https://doi.org/10.3390/jcm6120116'], con: ['Consenso de imagen, Zhang 2025', 'https://doi.org/10.3389/fonc.2025.1626584'],
  pap: ['Lee 2007, hiperostosis en papiloma', 'https://pubmed.ncbi.nlm.nih.gov/17416809/'], sham: ['Sham 2008, TC en papiloma', 'https://doi.org/10.2500/ajr.2008.22.3142'],
  ang: ['Lloyd 2000, angiofibroma', 'https://doi.org/10.1258/0022215001906642'], hon: ['Lee 2020, bola fúngica', 'https://doi.org/10.1016/j.oooo.2019.08.008'],
  uh: ['Öztürk Taşkıran 2026, densidad en TC', 'https://doi.org/10.3390/tomography12100151'], uni: ['Gomes 2020, enfermedad unilateral', 'https://doi.org/10.1016/j.otorri.2018.11.002']
};
const n = v => String(v).replace('.', ',');

export function signos(t) {
  const h = t.hueso, V = t.vecinos || {}, z = k => h.zonas.find(x => x.zona === k)?.falta_cm2 || 0, sen = k => t.senos_ocupados?.find(x => x.zona === k), en = k => (t.lugar || []).find(x => x.zona === k)?.parte || 0, p = V.pterigopalatina;
  const s = { oseo: t.osea, falta: h.falta_cm2, expande: h.expandido_cm2 >= 1, restos: h.restos_cm2 >= 1.8, hiper: t.hiperostosis, cal: t.calcificacion, fuera: t.fuera_ml, en, ep: t.epicentro };
  s.destruye = s.falta >= 1; s.craneo = (V.cerebro?.contacto_cm2 || 0) >= .8 || z('craneo') >= .3; s.orbita = (V.orbita?.adentro_ml || 0) >= .4 && !s.expande; s.ppf = !!p && p.ocupada >= 60 && p.grasa_otro > 30 && p.grasa < .5 * p.grasa_otro;
  s.sale = !!t.con_anatomia && s.fuera >= 1.5 && !s.expande; s.agresivo = s.destruye || s.orbita || s.sale && s.falta >= .5; s.quieto = !s.agresivo && !s.craneo && !s.ppf; s.uno = ['maxilar', 'esfenoides', 'frontal'].includes(t.epicentro) && en(t.epicentro) >= 85; s.lleno = (sen(t.epicentro)?.tumor || 0) >= 75;
  s.uh = t.calibrada && !t.osea ? t.uh : null; s.homog = t.heterogeneidad !== null && t.heterogeneidad <= 5; s.hetero = t.heterogeneidad >= 9 && !t.calcificacion || t.sec_ml > .15 * t.volumen_ml; s.grande = t.mayor_mm >= 40; return s;
}

export function sugerir(t, c = {}) {
  const s = signos(t), uh = c.contraste ? null : s.uh, L = [], joven = c.edad != null && c.edad < 25, mayor = c.edad >= 50;
  const D = (nombre, clase, fuentes, f) => { const d = { nombre, clase, fuentes, puntos: 0, favor: [], contra: [] }; f((v, p, txt) => { if (v) { d.puntos += p; d.favor.push(txt); } }, (v, p, txt) => { if (v) { d.puntos -= p; d.contra.push(txt); } }, () => { d.puntos = -99; }); if (d.puntos > 0) L.push(d); };
  const pared = `falta pared ósea (${n(s.falta)} cm²)`;
  if (s.oseo) {
    const den = t.densidad_osea || { p10: t.uh, p90: t.uh };
    D('Osteoma', 'Benigno', ['con'], (a, b) => { a(t.uh >= 600, 4, `densidad de hueso compacto (${t.uh} UH)`); a(['frontal', 'etmoides', 'olfatoria'].includes(s.ep), 1, 'ubicación frontoetmoidal'); a(!s.grande, 1, 'tamaño chico o mediano'); b(t.uh < 450, 3, 'menos denso que un osteoma habitual'); });
    D('Displasia fibrosa', 'Benigno', ['con'], (a, b) => { a(t.uh >= 150 && t.uh < 600, 3, `densidad intermedia, tipo vidrio esmerilado (${t.uh} UH)`); a(den.p90 - den.p10 < 300 && t.uh < 600, 1, 'densidad pareja'); a(joven, 1, 'edad joven'); b(t.uh >= 700, 3, 'demasiado denso'); });
    D('Fibroma osificante', 'Benigno', ['con'], (a, b) => { a(t.uh >= 150 && t.uh < 700, 2, 'mezcla de hueso y tejido fibroso'); a(den.p90 - den.p10 >= 300 && t.uh < 700, 2, 'densidad despareja'); b(t.uh >= 800, 2, 'demasiado denso'); });
    D('Osteosarcoma o condrosarcoma', 'Maligno', ['con'], (a, b) => { a(t.uh < 700 && den.p90 - den.p10 >= 450, 2, 'densidad muy despareja'); a(t.limites.blando > 45, 1, 'límite poco definido con partes blandas'); b(t.uh >= 700 && t.limites.blando <= 45, 2, 'denso y bien delimitado'); });
  } else {
    D('Carcinoma escamoso', 'Maligno', ['mal', 'con'], (a, b) => {
      a(s.destruye, 3, pared); a(s.ep === 'maxilar' || s.ep === 'nasal', 1, `ubicación ${s.ep === 'maxilar' ? 'maxilar' : 'en la fosa nasal'}, la más frecuente`); a(s.orbita, 1, 'entra en la órbita'); a(s.sale, 1, 'sale de los límites de los senos'); a(s.hetero, 1, 'contenido desparejo, compatible con necrosis'); a(mayor, 1, 'más de 50 años'); a(uh >= 40, 1, `densidad de ${uh} UH`);
      b(s.quieto, 4, 'no hay destrucción ósea clara'); b(s.expande && !s.destruye, 2, 'expande el hueso en vez de destruirlo'); b(joven, 2, 'edad joven'); });
    D('Papiloma invertido', 'Benigno, con potencial maligno', ['pap', 'sham'], (a, b) => {
      a(s.hiper, 4, `hueso engrosado localizado (${n(s.hiper?.espesor_mm)} mm): puede marcar el sitio de inserción`); a(s.en('maxilar') >= 5 && s.en('nasal') >= 5, 2, 'ocupa la fosa nasal y el maxilar'); a(!s.destruye && s.falta >= .3, 1, 'adelgaza la pared más de lo que la destruye'); a(uh >= 37, 1, `densidad de ${uh} UH, mayor que la habitual de un pólipo`); a(c.edad >= 40, 1, 'más de 40 años');
      b(s.destruye && s.falta >= 1.5, 2, 'destruye bastante hueso: si es un papiloma, hay que descartar carcinoma asociado'); b(joven, 2, 'edad joven'); b(uh !== null && uh < 28, 2, 'densidad baja'); });
    D('Angiofibroma juvenil', 'Benigno, muy vascularizado', ['ang'], (a, b, no) => { if (c.sexo === 'F' || c.edad > 35 || !(s.ppf || s.ep === 'nasofaringe')) return no();
      a(s.ppf, 4, 'ocupa la fosa pterigopalatina y borra su grasa'); a(s.ep === 'nasofaringe', 2, 'está en la coana y la nasofaringe'); a((t.hueso.zonas.find(x => x.zona === 'posterior')?.falta_cm2 || 0) >= .5, 1, 'erosión detrás del agujero esfenopalatino'); a(c.sexo === 'M' && joven, 3, 'varón joven'); a(c.epistaxis, 1, 'epistaxis'); b(c.edad == null || !c.sexo, 1, 'es casi exclusivo de varones adolescentes: completá edad y sexo'); });
    D('Estesioneuroblastoma', 'Maligno', ['mal'], (a, b, no) => { if (s.ep !== 'olfatoria' && s.en('olfatoria') < 40) return no();
      a(true, 3, 'nace en la hendidura olfatoria'); a(s.craneo, 2, 'toca el cerebro sin hueso en el medio'); a(s.cal, 1, 'calcificaciones finas'); a(s.homog, 1, 'densidad pareja'); b(!s.craneo && !s.destruye, 2, 'no se ve compromiso de la lámina cribosa'); });
    D('Adenocarcinoma', 'Maligno', ['mal'], (a, b) => { a(['etmoides', 'olfatoria'].includes(s.ep), 2, 'ubicación etmoidal u olfatoria'); a(c.madera, 3, 'exposición a polvo de madera o cuero'); a(s.destruye || s.craneo, 2, s.destruye ? pared : 'llega a la base del cráneo'); a(s.cal, 1, 'calcificaciones'); a(mayor, 1, 'más de 50 años'); b(s.quieto, 3, 'no hay destrucción ósea clara'); });
    D('Linfoma', 'Maligno', ['mal'], (a, b) => { a(s.grande && s.homog, 2, 'masa grande de densidad pareja'); a(s.restos, 3, 'quedan paredes óseas dentro de la lesión: la atraviesa sin destruirlas'); a(s.sale && !s.destruye, 1, 'se extiende por fuera con poca destrucción'); a(c.edad >= 55, 1, 'más de 55 años'); b(s.falta >= 1.5, 1, 'destruye bastante hueso'); b(s.uno && s.quieto, 2, 'limitada a un seno, sin signos de agresividad'); b(uh !== null && uh < 28, 2, 'densidad baja'); });
    D('Carcinoma indiferenciado', 'Maligno', ['mal'], (a, b) => { a(['etmoides', 'olfatoria'].includes(s.ep), 1, 'ubicación alta'); a(s.grande && s.destruye, 1, 'grande y destructiva'); a([s.orbita, s.craneo, s.ppf].filter(Boolean).length > 1, 2, 'compromete varios espacios vecinos'); b(s.quieto, 3, 'no hay destrucción ósea clara'); b(s.cal, 1, 'no suele calcificar'); });
    D('Carcinoma adenoide quístico', 'Maligno', ['mal'], (a, b) => { a(s.ep === 'maxilar' && s.agresivo, 1, 'ubicación maxilar con compromiso óseo'); a(s.ppf, 2, 'llega a la fosa pterigopalatina, vía del nervio maxilar'); a(s.agresivo && s.expande, 1, 'mezcla expansión y destrucción'); b(s.quieto, 2, 'no hay destrucción ósea clara'); });
    D('Melanoma mucoso', 'Maligno', ['mal'], (a, b) => { a(s.ep === 'nasal', 2, 'nace en la fosa nasal'); a(c.epistaxis, 1, 'epistaxis'); a(c.edad >= 60, 1, 'más de 60 años'); a(s.destruye, 1, pared); b(s.quieto && !c.epistaxis, 2, 'no hay signos de agresividad'); });
    D('Rabdomiosarcoma', 'Maligno', ['mal', 'con'], (a, b, no) => { if (!joven) return no(); a(s.agresivo || s.ppf, 4, 'lesión agresiva en una persona joven'); b(s.cal, 1, 'rara vez calcifica'); });
    D('Bola fúngica', 'Inflamatorio', ['hon'], (a, b) => { a(s.cal && s.uno, 4, `calcificación dentro de un solo seno (hasta ${s.cal?.max_uh} UH)`); a(s.cal?.max_uh > 500, 1, 'calcificación muy densa'); a(s.hiper && s.cal, 1, 'pared del seno engrosada'); a(s.uno && s.lleno && s.cal, 1, 'seno ocupado'); b(s.agresivo, 3, 'la destrucción ósea no es lo habitual: si hay inmunosupresión, pensar en micosis invasiva'); });
    D('Mucocele', 'Benigno', ['con'], (a, b) => { a(s.expande, 4, `expande el seno con una cáscara ósea fina (${n(t.hueso.expandido_cm2)} cm²)`); a(uh !== null && uh < 30 && s.expande, 2, `densidad baja (${uh} UH)`); a(['frontal', 'etmoides'].includes(s.ep) && s.expande, 1, 'ubicación frontoetmoidal'); b(s.destruye, 1, pared); b(uh >= 40, 1, 'más denso que el moco habitual'); });
    D('Schwannoma u otra lesión benigna de crecimiento lento', 'Benigno', ['con'], (a, b) => { a(s.expande, 2, 'remodela el hueso sin destruirlo'); a(uh >= 30 && s.expande, 1, 'densidad de partes blandas'); b(s.destruye, 2, pared); });
    D('Pólipo o secreción retenida', 'Inflamatorio', ['uh', 'uni'], (a, b) => { a(s.quieto, 2, 'no se ven paredes destruidas'); a(uh !== null && uh < 30, 3, `densidad baja (${uh} UH)`); a(uh >= 30 && uh < 37, 1, `densidad de ${uh} UH`); a(s.uno && s.quieto, 1, 'limitada a un seno'); b(s.agresivo, 5, 'hay compromiso óseo'); b(s.hiper, 1, 'hay hueso engrosado localizado'); b(uh >= 40, 1, 'más densa que un pólipo habitual'); b(s.cal, 1, 'tiene calcificaciones'); b(s.craneo || s.ppf, 3, 'compromete espacios vecinos'); });
  }
  L.sort((a, b) => b.puntos - a.puntos); const top = L[0]?.puntos || 0, lista = L.filter((d, i) => i < 6 && d.puntos >= Math.max(2, .4 * top)); lista.forEach((d, i) => { d.nivel = d.puntos >= Math.max(4, .75 * top) ? 'Más compatible' : 'También posible'; });
  const alertas = [];
  if (!s.oseo) {
    if (s.agresivo) alertas.push('Hay signos de agresividad ósea. Manejala como maligna hasta tener la biopsia.');
    if (s.ppf || s.ep === 'nasofaringe') alertas.push('Por la ubicación puede ser una lesión muy vascularizada. Hacé imagen con contraste antes de biopsiar, y no la biopsies en el consultorio.');
    if (s.craneo) alertas.push('Toca el cerebro sin que se vea hueso en el medio. Descartá un meningoencefalocele con resonancia antes de biopsiar.');
  }
  for (const k of ['der', 'izq']) { const x = t.vecinos?.['carotida_' + k]; if (x && x.mm < 3) alertas.push(`Queda a ${n(x.mm)} mm del trayecto estimado de la carótida ${k === 'der' ? 'derecha' : 'izquierda'}. Confirmalo con angiotomografía o resonancia.`); const o = t.vecinos?.['optico_' + k]; if (o && o.mm < 1.5) alertas.push(`Está en contacto con el nervio óptico ${k === 'der' ? 'derecho' : 'izquierdo'}, o a menos de 1,5 mm.`); }
  return { lista, alertas, signos: s };
}
