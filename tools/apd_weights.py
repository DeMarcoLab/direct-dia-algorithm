#!/usr/bin/env python3
"""Convert AlphaPeptDeep's released pre-trained models into one .fdmodel file for fastdia.

fastdia runs AlphaPeptDeep's MS2 and RT models itself (`fastdia predict-lib`, docs/goals.md R7), so it
needs their weights in a flat format a C++ program can read without PyTorch. This script reads the
PyTorch `.pth` files from the AlphaPeptDeep release zip with the standard library and numpy only
(no PyTorch needed) and writes:

    magic "FDAPD001", uint32 n_info, n_info x (uint32 len, utf-8 "key=value"),
    uint32 n_tensors, n_tensors x (uint32 name_len, name, uint32 ndim, ndim x uint32 dims,
                                    prod(dims) x float32 little-endian)

Tensor names are "<model>.<PyTorch state_dict key>", e.g. "ms2.hidden_nn.bert.layer.0.attention.self.query.weight".

    python tools/apd_weights.py                       # download the release (~30 MB), write the default file
    python tools/apd_weights.py --zip pretrained_models_v3.zip --out apd.fdmodel

Default output: ~/.fastdia/models/alphapeptdeep-v3.fdmodel ($FASTDIA_MODEL_DIR overrides the folder),
where `fastdia predict-lib` looks for it.

AlphaPeptDeep (MannLabs, https://github.com/MannLabs/alphapeptdeep) and its pre-trained models are
Apache-2.0; see NOTICE. Zeng et al., Nat Commun 13, 7238 (2022).
"""
import argparse
import hashlib
import io
import os
import pickle
import struct
import sys
import urllib.request
import zipfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _deps import require  # noqa: E402

MODEL_URL = "https://github.com/MannLabs/alphapeptdeep/releases/download/pre-trained-models/pretrained_models_v3.zip"
MODELS = {"ms2": "generic/ms2.pth", "rt": "generic/rt.pth", "ccs": "generic/ccs.pth"}
MAGIC = b"FDAPD001"

_DTYPES = {"FloatStorage": "<f4", "DoubleStorage": "<f8", "HalfStorage": "<f2", "LongStorage": "<i8",
           "IntStorage": "<i4", "ShortStorage": "<i2", "CharStorage": "i1", "ByteStorage": "u1",
           "BoolStorage": "?", "BFloat16Storage": None}


class _Storage:
    def __init__(self, kind, key):
        self.kind, self.key = kind, key


def _rebuild_tensor(storage, offset, size, stride, *rest):
    return ("tensor", storage, offset, tuple(size), tuple(stride))


class _Unpickler(pickle.Unpickler):
    """Reads a torch.save() pickle into numpy arrays without importing torch."""

    def find_class(self, module, name):
        if module == "torch._utils" and name in ("_rebuild_tensor_v2", "_rebuild_tensor"):
            return _rebuild_tensor
        if module == "torch" and name.endswith("Storage"):
            return name
        if module == "collections" and name == "OrderedDict":
            import collections
            return collections.OrderedDict
        if module == "torch._utils" and name == "_rebuild_parameter":
            return lambda data, requires_grad, hooks: data
        raise pickle.UnpicklingError(f"unexpected object in the model file: {module}.{name}")

    def persistent_load(self, pid):
        # ('storage', storage_type, key, location, numel)
        kind = pid[1] if isinstance(pid[1], str) else getattr(pid[1], "__name__", str(pid[1]))
        return _Storage(kind, pid[2])


def read_pth(data):
    """state_dict of a torch.save() zip (bytes) -> {name: float32 numpy array}."""
    np = require("numpy", "converting AlphaPeptDeep weights")
    z = zipfile.ZipFile(io.BytesIO(data))
    pkl = [n for n in z.namelist() if n.endswith("/data.pkl")][0]
    prefix = pkl[: -len("data.pkl")]
    obj = _Unpickler(io.BytesIO(z.read(pkl))).load()
    out = {}
    for name, t in obj.items():
        if not (isinstance(t, tuple) and t and t[0] == "tensor"):
            continue
        _, st, offset, size, stride = t
        dt = _DTYPES.get(st.kind)
        if dt is None:
            raise ValueError(f"{name}: unsupported storage {st.kind}")
        raw = np.frombuffer(z.read(prefix + "data/" + st.key), dtype=dt)
        if not size:
            arr = raw[offset:offset + 1].reshape(())
        else:
            arr = np.lib.stride_tricks.as_strided(raw[offset:], shape=size,
                                                  strides=[s * raw.itemsize for s in stride])
        out[name] = np.ascontiguousarray(arr, dtype=np.float32)
    return out


def convert(zip_bytes, out, source):
    z = zipfile.ZipFile(io.BytesIO(zip_bytes))
    names = set(z.namelist())
    info = [f"source={source}", f"sha256={hashlib.sha256(zip_bytes).hexdigest()}",
            "license=Apache-2.0 (AlphaPeptDeep, MannLabs)", "format=1"]
    tensors = []
    for model, path in MODELS.items():
        if path not in names:
            sys.exit(f"{source}: no {path} inside; is this the AlphaPeptDeep pretrained_models zip?")
        for k, v in read_pth(z.read(path)).items():
            tensors.append((f"{model}.{k}", v))
        const = path + ".model_const.yaml"
        if const in names:  # instruments and mod elements, in the order the models were trained with
            text = z.read(const).decode().replace("\r\n", "\n")
            info.append(f"{model}.model_const=" + text.replace("\n", "\\n"))
    tmp = out + ".part"
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(tmp, "wb") as f:
        f.write(MAGIC)
        f.write(struct.pack("<I", len(info)))
        for s in info:
            b = s.encode()
            f.write(struct.pack("<I", len(b)) + b)
        f.write(struct.pack("<I", len(tensors)))
        for name, v in tensors:
            b = name.encode()
            f.write(struct.pack("<I", len(b)) + b)
            f.write(struct.pack("<I", v.ndim))
            for d in v.shape:
                f.write(struct.pack("<I", d))
            f.write(v.astype("<f4").tobytes())
    os.replace(tmp, out)
    return len(tensors)


def default_out():
    d = os.environ.get("FASTDIA_MODEL_DIR") or os.path.join(os.path.expanduser("~"), ".fastdia", "models")
    return os.path.join(d, "alphapeptdeep-v3.fdmodel")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--zip", help="AlphaPeptDeep pretrained_models zip (default: download " + MODEL_URL + ")")
    ap.add_argument("--out", default=None, help="output .fdmodel (default " + default_out() + ")")
    a = ap.parse_args()
    out = a.out or default_out()
    if a.zip:
        with open(a.zip, "rb") as f:
            data = f.read()
        source = os.path.basename(a.zip)
    else:
        print(f"downloading {MODEL_URL}", file=sys.stderr)
        with urllib.request.urlopen(MODEL_URL, timeout=120) as r:
            data = r.read()
        source = MODEL_URL
    n = convert(data, out, source)
    print(f"wrote {out}: {n} tensors", file=sys.stderr)


if __name__ == "__main__":
    main()
