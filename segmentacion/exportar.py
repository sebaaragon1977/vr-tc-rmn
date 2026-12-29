#!/usr/bin/env python3
"""Pasa las redes de TotalSegmentator al formato que lee red3d.js: pesos en 8 bits (escala por canal) y el resto en 32 bits. Uso: python exportar.py ../modelos red..."""
import json, os, sys
import numpy as np
import nucleo, segmentar

norm = [f'encoder.stages.{e}.0.convs.{c}' for e in range(6) for c in (0, 1)]
capas = [n + '.conv' for n in norm]
for j in range(5): capas += [f'decoder.transpconvs.{j}'] + [f'decoder.stages.{j}.convs.{c}.conv' for c in (0, 1)]; norm += [f'decoder.stages.{j}.convs.{c}' for c in (0, 1)]
capas.append('decoder.seg_layers.4')

if __name__ == '__main__':
    for nombre in sys.argv[2:]:
        s = {k: v.numpy().astype('<f4') for k, v in segmentar.cargar(nombre).m.state_dict().items()}; b = bytearray()
        for n in capas:                                                     # el sesgo de cada convolución normalizada no influye: lo quita la normalización
            w = s[n + '.weight']; e = np.abs(w).reshape(len(w), -1).max(1) / 127; e[e == 0] = 1; b += e.tobytes() + np.round(w / e.reshape(-1, 1, 1, 1, 1)).astype('i1').tobytes(); b += b'\0' * (-len(b) % 4)
        for n in norm: b += s[n + '.norm.weight'].tobytes() + s[n + '.norm.bias'].tobytes()
        for n in capas:
            if 'convs.' not in n.replace('transpconvs', '') or 'seg' in n: b += s[n + '.bias'].tobytes()
        d = os.path.join(sys.argv[1], nombre); r = nucleo.REDES[nombre]
        open(d + '.bin', 'wb').write(b); json.dump(dict(bytes=len(b), clases=r['clases'], total=r['total']), open(d + '.json', 'w'), separators=(',', ':')); print(nombre, len(b) / 1e6, 'MB')
