#!/usr/bin/env python3
"""Pasa las redes de TotalSegmentator al formato del navegador: grafo ONNX + pesos en 8 bits (uno por canal). Uso: python exportar.py ../modelos red..."""
import io, json, os, sys
import numpy as np, onnx, torch
from onnx import numpy_helper as nh
import nucleo, segmentar

for nombre in sys.argv[2:]:
    m = segmentar.cargar(nombre).eval(); f = io.BytesIO(); x = torch.zeros(1, 1, 32, 64, 64); ejes = {2: 'z', 3: 'y', 4: 'x'}
    torch.onnx.export(m, (x,), f, opset_version=17, dynamo=False, input_names=['x'], output_names=['y'], dynamic_axes={'x': ejes, 'y': ejes})
    g = onnx.load_from_string(f.getvalue()); pesos, tramos, pos = bytearray(), [], 0
    for t in g.graph.initializer:
        w = nh.to_array(t)
        if w.ndim != 5: continue
        s = np.abs(w).reshape(len(w), -1).max(1).astype('<f4') / 127; s[s == 0] = 1; q = np.round(w / s.reshape(-1, 1, 1, 1, 1)).astype('i1')
        tramos.append([len(w), int(w[0].size)]); pesos += s.tobytes() + q.tobytes(); pesos += b'\0' * (-len(pesos) % 4)
        t.ClearField('raw_data'); t.ClearField('float_data'); t.data_location = onnx.TensorProto.EXTERNAL
        for k, v in dict(location='pesos', offset=pos, length=w.size * 4).items(): e = t.external_data.add(); e.key, e.value = k, str(v)
        pos += w.size * 4
    d = os.path.join(sys.argv[1], nombre); open(d + '.onnx', 'wb').write(g.SerializeToString()); open(d + '.bin', 'wb').write(pesos); json.dump(dict(bytes=pos, tramos=tramos), open(d + '.json', 'w'), separators=(',', ':')); print(nombre, len(tramos), len(pesos) / 1e6, 'MB')
