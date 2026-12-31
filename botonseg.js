// Botón Segmentar: lanza segmentador.js, muestra el avance y entrega el archivo .vrseg.
const PASO = { preparar: 'Preparando el cálculo', cavidades: 'Buscando la nariz y los senos', vasos: 'Buscando la carótida', orbita: 'Segmentando ojos y nervio óptico', senos: 'Segmentando maxilares y frontal', calculo: 'Separando las celdas y buscando el drenaje del frontal. Midiendo Keros y Lund-Mackay' };
const PESO = { cavidades: [.04, .2], vasos: [.2, .25], orbita: [.25, .45], senos: [.45, .88], calculo: [.88, 1] };

export function iniciarBoton(A, { $, cargarSeg, movil }) {
  let trabajo = null, propia = null; const nota = $('notaSeg'), barra = $('barraSeg');
  function parar() { trabajo?.terminate(); trabajo = null; barra.hidden = $('bCancelarSeg').hidden = true; nota.textContent = ''; A.pintar(); }
  async function segmentar({ parche = [80, 128, 128] } = {}) {
    const e = A.crudo; if (!e || trabajo) return;
    const placa = await navigator.gpu?.requestAdapter({ powerPreference: 'high-performance' }).catch(() => null);
    if (!placa) { nota.textContent = 'Este navegador no puede hacer el cálculo. Abrí esta página en Google Chrome, en la computadora.'; return; }
    if (trabajo || e !== A.crudo) return;
    const m = e.matriz, sep = [0, 1, 2].map(c => Math.hypot(m[c], m[4 + c], m[8 + c])), grueso = (e.grueso || Math.max(...sep)) > 1.5 ? ' Los cortes son gruesos: las celdas del receso pueden no separarse bien.' : '';
    const t0 = performance.now(), w = trabajo = new Worker(new URL('./segmentador.js', import.meta.url), { type: 'module' }), mal = t => { parar(); nota.textContent = t; };
    barra.hidden = $('bCancelarSeg').hidden = false; barra.value = 0; nota.textContent = PASO.preparar; A.pintar();
    w.onerror = err => { console.error(err); if (w === trabajo) mal('No se pudo iniciar el cálculo. Recargá la página y probá de nuevo.'); };
    w.onmessage = async ({ data: d }) => {
      if (w !== trabajo) return;
      if (d.tipo === 'avance') {
        const p = PESO[d.paso]; if (p) barra.value = Math.max(barra.value, p[0] + (p[1] - p[0]) * d.hecho / d.total);
        nota.textContent = (d.paso.startsWith('modelo:') ? `Descargando un modelo (solo la primera vez): ${Math.min(100, Math.round(100 * d.hecho / d.total))} %` : `${PASO[d.paso]}${d.total > 1 ? ` (${d.hecho + 1} de ${d.total})` : ''}`) + '. Dejá esta pestaña a la vista.';
      } else if (d.tipo === 'error') mal(d.memoria ? 'No alcanzó la memoria para segmentar. Cerrá otras pestañas y programas, y probá de nuevo.' : d.texto);
      else {
        const b = new Blob([d.archivo]); parar();
        try { await cargarSeg(b); propia = b; $('bGuardarSeg').hidden = false; nota.textContent = `Listo en ${Math.max(1, Math.round((performance.now() - t0) / 60000))} min.${grueso} Es una estimación automática: controlala sobre la imagen.`; } catch (x) { console.error(x); nota.textContent = x.message; }
      }
    };
    w.postMessage({ q: e.q, dims: e.dims, matriz: [...m], lo: e.lo, hi: e.hi, esp: Math.min(.6, Math.max(.55, Math.min(...sep))), parche, grueso: e.grueso || Math.max(...sep) });
  }
  $('bSegmentar').onclick = () => segmentar(); $('bCancelarSeg').onclick = parar; $('bSegmentar').hidden = movil;
  $('bGuardarSeg').onclick = () => { const a = document.createElement('a'); a.href = URL.createObjectURL(propia); a.download = 'segmentacion.vrseg'; a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 5000); };
  addEventListener('beforeunload', e => { if (trabajo) e.preventDefault(); });
  A.segmentar = segmentar;
  return {
    guardable(b) { propia = b; $('bGuardarSeg').hidden = false; }, ocupado: () => !!trabajo,
    // estudio nuevo: corta lo que esté en curso y guarda los datos sin procesar
    estudio(b) { parar(); propia = null; $('bGuardarSeg').hidden = true; A.crudo = b?.modalidad === 'CT' && !movil ? b : null; if (movil) nota.textContent = 'Segmentá en la computadora, guardá el archivo y abrilo acá junto con el estudio.'; },
    pintar() { const b = $('bSegmentar'); b.disabled = !A.crudo || !!trabajo; b.textContent = trabajo ? 'Segmentando' : A.seg.grupos.length ? 'Volver a segmentar' : 'Segmentar y buscar el drenaje frontal'; }
  };
}
