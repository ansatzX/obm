from ._native import LIB_DIR
import ctypes as ct

import numpy as np

from .gxtb import V

crosslib = ct.CDLL(str(LIB_DIR / "libobm.so"))


def cross(a, b, x, y):
    m = len(a["C"])
    l = a["shell_l"]
    i = a["shell_atom"]
    o = np.cumsum(np.r_[0, np.tile(a["shell_nprim"], 2)], dtype=np.int32)
    xyz = np.vstack([x[i], y[i]])
    S = np.empty((2 * m, 2 * m))
    d = np.empty((3, 2 * m, 2 * m))
    v = [
        np.tile(l, 2),
        o,
        np.tile(a["prim_exp"], 2),
        np.r_[a["prim_coeff"], b["prim_coeff"]],
        xyz,
        S,
        d,
    ]
    if crosslib.obm_overlap(2 * len(i), *[V(y.ctypes.data) for y in v]):
        raise RuntimeError("cross-overlap failed")
    return S[:m, m:]
