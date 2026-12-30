from ._native import LIB_DIR
import ctypes as ct

import numpy as np

lib = ct.CDLL(str(LIB_DIR / "libobm.so"))
V = ct.c_void_p
I = ct.c_int
D = ct.c_double


def fn(name, args, ret=I):
    f = getattr(lib, "obm_mr_" + name)
    f.argtypes = args
    f.restype = ret
    return f


new = fn("new", [I] * 4 + [V] * 4, V)
drop = fn("free", [V], None)
apply = fn("apply", [V] * 5)
project = fn("project", [V] * 3, None)
keys = fn("keys", [V] * 2, None)


def ptr(*xs):
    return [a.ctypes.data if a is not None else None for a in xs]


class CI:
    ctx = None

    def __init__(self, c, f, B, W, rank=1):
        self.f, self.B, self.W = [np.ascontiguousarray(x, float) for x in (f, B, W)]
        n = len(f)
        m = B.shape[-1]
        if not (f.shape == (n, n) and B.shape == W.shape == (n, n, m)):
            raise ValueError("invalid integral dimensions")
        info = np.zeros(3, np.int32)
        self.ctx = new(n, c, rank, m, *ptr(self.f, self.B, self.W, info))
        if not self.ctx:
            raise ValueError(info)
        self.d, self.cs = map(int, info[1:])
        self.key = np.empty(self.d, np.uint64)
        keys(self.ctx, *ptr(self.key))

    def __del__(self):
        if self.ctx:
            drop(self.ctx)

    def proj(self, x):
        x = np.array(x, float, order="C", copy=True)
        if x.shape != (self.d,):
            raise ValueError("CI vector length")
        tmp = np.empty_like(x)
        project(self.ctx, *ptr(x, tmp))
        return x

    def sigma(self, x):
        x = np.ascontiguousarray(x, float)
        if x.shape != (self.d,):
            raise ValueError("CI vector length")
        y = np.empty_like(x)
        rc = apply(self.ctx, *ptr(x, y, None, None))
        if rc:
            raise RuntimeError(rc)
        return y


import atexit

counts = np.zeros(6, np.int32)
plan = fn("plan", [V], V)(*ptr(counts))
if not plan or tuple(counts[:4]) != (175, 210, 210, 364):
    raise RuntimeError("invalid singlet basis")
atexit.register(fn("plan_free", [V], None), plan)
fast = fn("fast", [V, I, I, I] + [V] * 6 + [I, V, V], V)


class Fast(CI):
    def __init__(self, c, p, XG):
        self.p = p
        self.XG = XG
        self.f, self.B, self.W = p[-3:]
        n = len(self.f)
        info = np.zeros(3, np.int32)
        self.ctx = fast(
            plan,
            n,
            c,
            self.B.shape[-1],
            *ptr(*p[-3:], XG[: n * n], XG[n * n :], p[7]),
            len(p[0]) - 1,
            *ptr(p[0], info),
        )
        if not self.ctx:
            raise ValueError(info)
        self.d = self.cs = int(info[1])
        self.key = None
