from .parameters import settings
from ._native import LIB_DIR
import ctypes as ct
from functools import lru_cache

import numpy as np

_gx = ct.CDLL(str(LIB_DIR / "libgxtb.so"))
_gx.gx_element.argtypes = [ct.c_int] + [ct.c_void_p] * 5


def param(z):
    l = np.zeros(8, np.int32)
    e = np.zeros((4, 9))
    c = np.zeros_like(e)
    g = np.empty(1)
    o = np.zeros(4)
    n = _gx.gx_element(z, *[a.ctypes.data for a in [l, e, c, g, o]])
    if not 0 < n <= 4:
        raise ValueError(z)
    return dict(
        gam=settings(z).two_center,
        shells={
            str(i) + "spdf"[l[2 * i]]: dict(
                refocc=o[i],
                q_vszp=dict(expos=e[i, : l[2 * i + 1]], coeffs=c[i, : l[2 * i + 1]]),
            )
            for i in range(n)
        },
    )


class _Elements:
    def __getitem__(self, z):
        return param(z)


P = _Elements()
so = ct.CDLL(str(LIB_DIR / "libobm.so"))


def call(key, *args):
    ptr = []
    for a in args:
        if isinstance(a, np.ndarray):
            if not (
                a.flags.c_contiguous
                and a.flags.aligned
                and a.dtype in (np.dtype("int32"), np.dtype("float64"))
            ):
                raise TypeError("invalid native buffer")
            ptr.append(
                a.ctypes.data_as(
                    ct.POINTER(ct.c_int32 if a.dtype == np.int32 else ct.c_double)
                )
            )
        elif isinstance(a, float):
            ptr.append(ct.c_double(a))
        else:
            ptr.append(a)
    rc = getattr(so, "obm_" + key)(*ptr)
    if rc:
        raise ValueError((key, rc))


def arr(a):
    return np.ascontiguousarray(a, dtype="d")


def ints(a):
    return np.ascontiguousarray(a, dtype=np.int32)


def basis(a):
    return [
        ["spdf".index(k[-1]), *zip(v["q_vszp"]["expos"], v["q_vszp"]["coeffs"])]
        for k, v in P[a]["shells"].items()
    ]


def desc(bs):
    sh = [v for b in bs for v in b]
    l = ints([v[0] for v in sh])
    off = ints(np.cumsum([0] + [len(v) - 1 for v in sh]))
    e, c = arr([p for v in sh for p in v[1:]]).T
    return int(sum(2 * l + 1)), (len(l), l, off, arr(e), arr(c))


def eri(b):
    n, args = desc([b])
    V = np.empty((n,) * 4)
    call("eri", *args, V)
    return V


def overlap(bs, r, der=True):
    n, args = desc(bs)
    S = np.empty((n, n))
    D = np.empty((3, n, n)) if der else None
    call("overlap", *args, arr(np.repeat(r, list(map(len, bs)), axis=0)), S, D)
    return S, D


def val(a):
    return round(sum(v["refocc"] for v in P[a]["shells"].values()))


def atomic(a):
    return _atomic(tuple(tuple(row) for row in basis(a)), settings(a).one_center)


@lru_cache(128)
def _atomic(shells, hardness):
    V = eri(shells)
    return V.ravel() * (hardness / V.flat[0])


@lru_cache(None)
def spin():
    p = np.empty((175, 400))
    call("spin", p)
    return p


def ci(h):
    e = np.empty(2)
    c = np.empty((2, 400))
    call("ci", spin(), h, e, c)
    return e, c


def dm(l, r):
    z = np.empty(1333)
    call("dm", l, r, z)
    return z


def contract(h, d):
    z = np.empty(1)
    call("contract", h, d, z)
    return z[0]
