# Visor de tomografía y resonancia en 3D (VR)

Visor web para computadora y Meta Quest (WebXR). Todo corre en el navegador: los estudios propios se abren en el dispositivo y no se suben a ningún lado.

**No subas estudios de pacientes a este repositorio: es público.**

## Qué hace
- Muestra hueso, piel y vías aéreas a partir del volumen completo, en tamaño real.
- Recorta con una caja de seis lados o con un plano libre, y muestra la imagen original en la cara de corte.
- En el casco se usa con controles o con las manos. La realidad aumentada se prende y apaga desde el menú, si el casco lo permite.
- Cierra huecos en el hueso fino hasta el tamaño elegido (0 a 8 mm) y marca en otro color lo rellenado, que es una estimación. Puede tapar orificios reales más chicos que ese tamaño.
- Muestra estructuras segmentadas (ojos, nervio óptico, carótida interna, maxilar interna, senos, celdas del receso frontal) y el recorrido del drenaje del frontal, en 3D y proyectado sobre la cara de corte (más tenue donde se aleja del corte; si es dudoso se avisa en el texto). Los senos se ven sólidos o translúcidos.
- Abre series DICOM propias: `.zip`, archivos sueltos o carpeta (carpeta solo en computadora). Lee DICOM sin comprimir y JPEG sin pérdida.

## Archivos
- `index.html`, `app.js`: pantalla y estado. `render.js`: trazado de rayos. `xr.js`: VR, manos y menú.
- `volumen.js`: prepara el volumen. El canal G de la textura es una etiqueta por voxel (exterior, cuerpo, aire), pensado para sumar segmentación.
- `relleno.js`: cierre de huecos óseos, en un trabajador aparte.
- `segmentos.js`: estructuras y recorrido del drenaje. `botonseg.js`, `segmentador.js`, `red3d.js`: botón Segmentar; el último corre las redes en la placa de video (WebGPU).
- `segmentacion/medidas.py`: Keros, riesgo en la lamela lateral, arterias etmoidales, dehiscencias y Lund-Mackay. `medidas.js`: el panel que los muestra.
- `segmentacion/nucleo.py`: el cálculo, compartido por el botón y `segmentar.py`. `segmentacion/exportar.py`: pasa las redes a `modelos/`.
- `dicom.js`: lectura de DICOM. `datos/`: estudios de muestra.

Para probarlo en la computadora: `python3 -m http.server` en esta carpeta.

## Segmentar un estudio propio
En la computadora, con Google Chrome: se abre la carpeta DICOM y se toca **Segmentar y buscar el drenaje frontal**. El cálculo corre en el navegador, sobre la placa de video; el estudio no se sube. La primera vez descarga unos 180 MB de modelos y programa. El resultado se guarda con **Guardar para el Oculus** y en el casco se abre junto con el estudio.

**Cirugía virtual** (`cirugia.js`, `cirugia-calculo.js`): al abrir una celda del receso se la vacía junto con la pared que comparte con la vía, se busca otra vez el recorrido del drenaje y se mide el punto más estrecho antes y después. No abre la órbita, la base del cráneo ni el piso del frontal (no simula Draf IIb ni III). Es una simulación geométrica sin validar.

También se puede hacer sin navegador, con Python 3.10 o más nuevo:

    pip install -r segmentacion/requirements.txt
    python segmentacion/segmentar.py CARPETA_DICOM estudio.vrseg

- **Modelos de [TotalSegmentator](https://github.com/wasserth/TotalSegmentator) (Apache 2.0, reducidos a 8 bits):** ojos, nervio óptico, senos maxilares, base del frontal, carótida cervical.
- **Cálculo propio sobre el aire:** celdas etmoidales, esfenoides, drenaje del frontal y celdas del receso. El drenaje es el camino con más aire entre el seno frontal y el meato medio.
- **Nombre de las celdas (`ifac.py`):** clasificación IFAC ([Wormald et al., 2016](https://doi.org/10.1002/alr.21738)). Anteriores: agger nasi, supra agger, supra agger frontal. Posteriores: supra bulla, supra bulla frontal, supraorbitaria. Medial: septal frontal. Se agrega la bulla etmoidal. Son reglas de posición respecto del drenaje, la órbita, el seno frontal y la lamela basal; lo que no cumple ninguna queda como "otras etmoidales anteriores".
- **Lamela basal:** la lámina que cruza el laberinto en sentido coronal sin partir celdas, cerca de 10 mm por delante del conducto óptico, elegida en conjunto para los dos lados. Separa etmoides anterior de posterior, también en Lund-Mackay. Si hay otra lámina casi igual de buena, avisa que es dudosa.
- **Calibre del drenaje (`via.py`):** en cada punto del trayecto, el mayor círculo de aire que entra en el corte perpendicular. Se informa el punto más estrecho del receso (no el de la hendidura del meato), qué celdas lo rodean y los tramos sin aire. Con vóxeles de 0,5 a 0,6 mm es aproximado.
- **Celdas y senos velados:** sin aire, se buscan los compartimientos de partes blandas rodeados de pared ósea; el maxilar y el frontal salen del contorno de la red. Se muestran en un tono más oscuro. Probado solo con celdas veladas de forma simulada.
- **Estimado, no medido:** carótida petrosa y paraselar, y maxilar interna. Sin contraste se trazan por referencias óseas.
- **Límites:** no está validado contra segmentaciones manuales. Necesita senos aireados y cortes de 1 mm o menos para separar bien el receso.
- **Keros:** profundidad de la fosa olfatoria corte por corte, con la cabeza enderezada por las órbitas (I menos de 3,5 mm, II menos de 7,5 mm, III desde 7,5 mm). El riesgo sale solo de esa profundidad. Si el hueso del techo no se distingue, no se informa.
- **Arterias etmoidales:** se buscan cerca de su posición habitual (16 y 5 mm por delante del conducto óptico). La posterior rara vez se distingue. La dehiscencia solo se evalúa con cortes de 1 mm o menos y la arteria bien visible.
- **Lund-Mackay:** 0 menos de 10 % ocupado, 2 más de 93 %, 1 en el medio. Si el maxilar no tiene aire, el complejo osteomeatal se da por bloqueado. Probado con TC normales y con senos ocupados de forma simulada, no con poliposis reales.

## Marcar un tumor

`tumor.js` (panel), `tumor-trabajador.js` (Pyodide), `segmentacion/tumor.py` (cálculo) y `tumor-dx.js` (diagnósticos diferenciales). Se toca la lesión sobre la cara de corte y se segmenta; con más puntos adentro o afuera se corrige. Solo TC y solo en computadora. El archivo guardado lleva el tumor y el informe, y se abre en el casco.

- **Límites:** densidad alrededor del punto (con tolerancia regulable), aire, grasa y hueso, incluidas las láminas finas. No pasa por huecos menores al elegido. Donde la densidad no alcanza, compara con el otro lado de la cara: el tejido que se repite en espejo se toma como normal.
- **Hueso:** pared que falta por zona, expansión con cáscara ósea, hueso engrosado (posible inserción de un papiloma invertido) y láminas conservadas adentro de la lesión.
- **Vecinos:** órbita, cerebro, nervio óptico, carótida (trayecto estimado) y fosa pterigopalatina. Necesita la segmentación previa de los senos.
- **Diagnósticos:** reglas a favor y en contra de cada uno, con su fuente. No son probabilidades. La densidad solo cuenta en TC sin contraste, y no en cone beam.

Límites: se probó solo con lesiones simuladas sobre la TC de muestra (cortes de 2,5 mm), donde coincidió con la lesión real entre 0,85 y 0,96 (índice de Dice). La excepción es una lesión olfatoria con extensión intracraneal (0,61 con un punto, 0,68 con dos): en la TC tiene la misma densidad que el cerebro y esa parte no se sigue. Los umbrales se ajustaron con esos mismos casos, así que el resultado en pacientes puede ser peor. Una TC sin contraste no separa bien tumor de secreción retenida. No reemplaza la resonancia ni la biopsia.

Fuentes: [Lee 2007](https://pubmed.ncbi.nlm.nih.gov/17416809/), [Sham 2008](https://doi.org/10.2500/ajr.2008.22.3142), [Kawaguchi 2017](https://doi.org/10.3390/jcm6120116), [Lloyd 2000](https://doi.org/10.1258/0022215001906642), [Gomes 2020](https://doi.org/10.1016/j.otorri.2018.11.002), [Lee 2020](https://doi.org/10.1016/j.oooo.2019.08.008), [consenso 2025](https://doi.org/10.3389/fonc.2025.1626584), [Öztürk Taşkıran 2026](https://doi.org/10.3390/tomography12100151).

## Datos de muestra
CT-MR Brain y CBCT-MR Head de [3D Slicer](https://github.com/Slicer/Slicer/blob/main/Modules/Scripted/SampleData/SampleData.py), donados por las personas estudiadas para uso sin restricciones. La segmentación de la TC de cabeza se generó con `segmentar.py`. Fueron remuestreados y convertidos a 8 bits.

Herramienta de docencia y planificación visual. No sirve para diagnóstico ni para navegación quirúrgica.
