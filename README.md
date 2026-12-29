# Visor de tomografía y resonancia en 3D (VR)

Visor web para computadora y Meta Quest (WebXR). Todo corre en el navegador: los estudios propios se abren en el dispositivo y no se suben a ningún lado.

**No subas estudios de pacientes a este repositorio: es público.**

## Qué hace
- Muestra hueso, piel y vías aéreas a partir del volumen completo, en tamaño real.
- Recorta con una caja de seis lados o con un plano libre, y muestra la imagen original en la cara de corte.
- En el casco se usa con controles o con las manos. La realidad aumentada se prende y apaga desde el menú, si el casco lo permite.
- Cierra huecos en el hueso fino hasta el tamaño elegido (0 a 8 mm) y marca en otro color lo rellenado, que es una estimación. Puede tapar orificios reales más chicos que ese tamaño.
- Abre series DICOM propias: `.zip`, archivos sueltos o carpeta (carpeta solo en computadora). Lee DICOM sin comprimir y JPEG sin pérdida.

## Archivos
- `index.html`, `app.js`: pantalla y estado. `render.js`: trazado de rayos. `xr.js`: VR, manos y menú.
- `volumen.js`: prepara el volumen. El canal G de la textura es una etiqueta por voxel (exterior, cuerpo, aire), pensado para sumar segmentación.
- `relleno.js`: cierre de huecos óseos, en un trabajador aparte.
- `dicom.js`: lectura de DICOM. `datos/`: estudios de muestra.

Para probarlo en la computadora: `python3 -m http.server` en esta carpeta.

## Datos de muestra
CT-MR Brain y CBCT-MR Head de [3D Slicer](https://github.com/Slicer/Slicer/blob/main/Modules/Scripted/SampleData/SampleData.py), donados por las personas estudiadas para uso sin restricciones. Fueron remuestreados y convertidos a 8 bits.

Herramienta de docencia y planificación visual. No sirve para diagnóstico ni para navegación quirúrgica.
