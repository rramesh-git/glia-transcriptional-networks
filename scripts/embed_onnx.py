"""Embed external-data weights into the ONNX file so it ships as one asset,
and sanity-check inference with onnxruntime."""
import math
import os

import numpy as np
import onnx

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
path = os.path.join(ROOT, "app", "tf_cnn.onnx")
m = onnx.load(path)  # pulls in the .data sidecar

n = 0
for init in m.graph.initializer:
    dims = list(init.dims)
    if len(dims) > 1:
        n += math.prod(dims)
    init.ClearField("external_data")
    init.data_location = 0
sidecar = path + ".data"
if os.path.exists(sidecar):
    os.remove(sidecar)
onnx.save(m, path)
print(f"embedded {n} params, size {os.path.getsize(path)} bytes, sidecar removed: {not os.path.exists(sidecar)}")

import onnxruntime as ort

sess = ort.InferenceSession(path, providers=["CPUExecutionProvider"])
rng = np.random.default_rng(7)
seq = "".join("ACGT"[rng.integers(4)] for _ in range(500))
arr = np.zeros((1, 4, 500), dtype=np.float32)
for i, ch in enumerate(seq):
    arr[0, "ACGT".index(ch), i] = 1.0
out = sess.run(["tf_scores"], {"sequence": arr})[0]
print("output shape:", out.shape)
print("score range:", float(out.min()), float(out.max()))
top = out[0].argsort()[::-1][:5]
import json

meta = json.load(open(os.path.join(ROOT, "app", "tf_cnn_meta.json"), encoding="utf-8"))
for t in top:
    print(f"  {meta['tasks'][t]}: {float(out[0][t]):.3f}")
