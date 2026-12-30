"""Map an angular tape into dense matrix sums, for discovery only."""

from collections import defaultdict
from array import array
from pathlib import Path
import numpy as np
import ctypes
import subprocess
from crush import pieces, point, unity
from tempfile import TemporaryDirectory


def shared():
    with TemporaryDirectory() as tmp:
        lib = Path(tmp) / "lib.so"
        subprocess.run(
            [
                "c++",
                "-fPIC",
                "-shared",
                "-O3",
                "-std=c++17",
                str(Path(__file__).with_name("add.cpp")),
                "-o",
                str(lib),
            ],
            check=True,
        )
        fn = ctypes.CDLL(str(lib)).fill
        i32 = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
        value = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
        fn.argtypes = [
            ctypes.c_int,
            ctypes.c_int,
            i32,
            i32,
            i32,
            i32,
            value,
            value,
            value,
            value,
            value,
        ]
        fn.restype = None
        return fn


def group():
    return [array("i", [0]), array("i"), array("i"), array("i"), array("d"), {}]


def layout(ids, cap, raw, only=None, skip=None):
    res = defaultdict(group)
    for i, d, terms in pieces(cap, raw, only):
        if ids[i] < 0:
            continue
        ptr, src, dst, codes, value, idx = res[d]
        src.append(ids[i])
        for j, w, k, key in terms:
            if ids[j] < 0 or (skip is not None and skip(i, j)):
                continue
            dst.append(ids[j])
            codes.append(idx.setdefault(key, len(idx)))
            value.append(1e-9 * w / k)
        ptr.append(len(dst))
    data = []
    for d, (ptr, src, dst, codes, value, idx) in sorted(res.items()):
        if not idx:
            continue
        mats = np.array([unity(d) - point(key) for key in idx], order="C")
        data.append(
            (d, len(src), *(np.asarray(a) for a in [ptr, src, dst, codes, value]), mats)
        )
    return data


def build(items):
    fn = shared()
    low = total = 0
    for d, n, ptr, src, dst, codes, value, mat in items:
        if not (
            1 <= d < 1000
            and 0 < n < 2**31
            and len(src) == n
            and len(ptr) == n + 1
            and ptr[0] == 0
            and ptr[-1] == len(dst) == len(codes) == len(value)
            and (np.diff(ptr) >= 0).all()
            and mat.shape[1:] == (d, d)
            and 0 <= codes.min()
            and codes.max() < len(mat)
            and min(src.min(), dst.min()) >= 0
        ):
            raise ValueError("index range")
        low = max(low, int(src.max()) + 1)
        total = max(total, int(dst.max()) + 1)

    def saved(x, y, z):
        xx = np.r_[x, z]
        yy = np.r_[y, z]
        if (
            x.ndim != 1
            or y.shape != x.shape
            or z.ndim != 1
            or len(x) < low
            or total > len(xx)
        ):
            raise ValueError("weight range")
        out = np.zeros(len(x))
        for d, n, ptr, src, dst, codes, value, mat in items:
            a = np.zeros((n, d, d))
            fn(d, n, ptr, src, dst, codes, value, mat, xx, yy, a)
            out += np.bincount(src, np.linalg.eigvalsh(a)[:, 0], minlength=len(x))
        return out

    return saved
