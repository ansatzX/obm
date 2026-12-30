import atexit
import ctypes as ct
from types import SimpleNamespace

import numpy as np

from .parameters import settings
from .basis import call, so

ctx = ct.c_void_p()
call("cache", ct.byref(ctx))
atexit.register(so.obm_free_cache, ctx)


def buffers(q):
    n = q.n
    so.obm_bytes.restype = ct.c_size_t
    nb = so.obm_bytes(n, q.na, ct.c_void_p(q.f.ctypes.data))
    return SimpleNamespace(
        work=ct.create_string_buffer(nb),
        ref=np.empty(3),
        tdm1=np.empty(36),
        ids=np.empty(6, dtype="i"),
        U=np.empty((n, 6)),
        h=np.empty(1333),
        E=np.empty(2),
        ci=np.empty((2, 400)),
        dm=np.empty((3, 1333)),
        S=np.empty((3, n, n)),
        C=np.empty((3, n, n)),
        e=np.empty((3, n)),
        occ=np.empty((3, n)),
        r=np.empty((3, q.na, 3)),
    )


def forward(q, b, select=True):
    call(
        "forward",
        ctx,
        b.work,
        q.n,
        q.na,
        q.f,
        q.r,
        q.g,
        q.S,
        q.C,
        q.e,
        q.occ,
        q.o,
        q.energy,
        q.V,
        len(q.target),
        q.target,
        len(q.target) // 2,
        settings().ax,
        int(select),
        b.ids,
        b.U,
        b.h,
        b.E,
        b.ci,
        b.dm,
    )


def adjoint(q, b):
    call(
        "adjoint",
        b.work,
        q.n,
        q.na,
        q.f,
        q.r,
        q.C,
        q.e,
        q.o,
        q.V,
        settings().ax,
        b.U,
        b.ci,
        b.dm,
        b.S,
        b.C,
        b.e,
        b.occ,
        b.r,
        b.ref,
        b.tdm1,
    )


def run(q, b=None, select=True, grad=True):
    if b is None:
        b = buffers(q)
    forward(q, b, select)
    if grad:
        adjoint(q, b)
    return b
