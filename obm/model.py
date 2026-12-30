import time
from types import SimpleNamespace

import numpy as np

from .parameters import settings
from . import gxtb as gx
from . import mr as m
from .basis import P, arr, atomic, ints
from .mr import D, I, V, fn, ptr

mapping = fn("map", [I] * 4 + [V] * 19 + [D])
solveci = fn("solve", [V, I, I, D, V, V, V, I])


def run(
    z,
    x,
    rank=1,
    grad=True,
    tol=1.0e-11,
    warm=None,
    cap=64,
    steps=200,
    fast=False,
    previous=None,
):
    if fast and rank != 1:
        raise ValueError("projected solver uses FOCI")
    t0 = time.perf_counter()
    z = ints(z)
    x = arr(x)
    a = gx.run(z, x, gradient=False)
    n = len(a["eps"])
    c = round(sum(a["occ"])) // 2 - 3
    if n > 500 or c < 0 or c + 6 > n:
        raise ValueError("unsupported MRCI orbital dimensions")
    f = ints(
        np.searchsorted(
            np.repeat(a["shell_atom"], 2 * a["shell_l"] + 1), np.arange(len(z) + 1)
        )
    )
    if previous is not None:
        from .track import order

        ix, warm = order(previous, a, x, c)
    else:
        ix = np.arange(n)
    inv = np.argsort(ix)
    t = int(np.sum(np.diff(f) ** 2))
    p = [
        f,
        x,
        arr([P[j]["gam"] for j in z]),
        a["S"],
        arr(a["C"][:, ix]),
        arr(a["eps"][ix]),
        arr(a["occ"][ix]),
        np.concatenate([atomic(j) for j in z]),
        arr([a["energy"]]),
        np.empty((n, n)),
        np.empty((n, n, t)),
        np.empty((n, n, t)),
    ]

    def map0(args, delta):
        rc = mapping(n, len(z), c, t, *ptr(*p, *args), delta)
        if rc:
            raise ValueError(rc)

    XG = np.empty(n * n + len(z) ** 2)
    map0([None, XG] + [None] * 5, 0)
    ci = m.Fast(c, p, XG) if fast else m.CI(c, *p[-3:], rank)
    E = np.zeros(2)
    roots = np.zeros((2, ci.d))
    stats = np.zeros(5)
    if warm is not None:
        roots[:] = warm
    t1 = time.perf_counter()
    rc = solveci(ci.ctx, cap, steps, tol, *ptr(E, roots, stats), warm is not None)
    t2 = time.perf_counter()
    if rc:
        raise ValueError(("Davidson", rc, stats, E))
    b = SimpleNamespace(
        order=ix,
        ids=ix[c : c + 6],
        E=E + p[-4],
        roots=roots,
        n=n,
        c=c,
        dim=ci.cs,
        nd=ci.d,
        res=stats,
        reference=a,
        keys=ci.key,
        xyz=x,
        times=[t1 - t0, t2 - t1],
        p=p,
    )
    if not grad:
        return b
    b.ref = arr([1.0, 1.0, 0.0])
    b.S = np.empty((3, n, n))
    b.C = np.empty_like(b.S)
    b.e = np.empty((3, n))
    b.occ = np.empty_like(b.e)
    b.r = np.empty((3, len(z), 3))
    b.dm = np.zeros_like(b.S)
    for k, (l, r) in enumerate([(0, 0), (1, 1), (0, 1)]):
        pair = np.zeros((2, n, n, t))
        rc = m.apply(ci.ctx, *ptr(roots[r], roots[l], b.dm[k], pair))
        if rc:
            raise RuntimeError(("RDM", rc))
        map0([b.dm[k], pair, b.S[k], b.C[k], b.e[k], b.occ[k], b.r[k]], b.ref[k])
    b.C = arr(b.C[:, :, inv])
    b.e = arr(b.e[:, inv])
    b.occ = arr(b.occ[:, inv])
    b.dm = arr(b.dm[:, inv, :][:, :, inv])
    b.times.append(time.perf_counter() - t2)
    out = np.empty((5, len(z), 3))
    stat = np.empty((4, 4))
    lib = gx.lib.gx_response
    lib.argtypes = [I, V, V, D, D] + [V] * 17 + [D, V, V]
    inp = [a[k] for k in "S D Q H q cn C eps occ".split()] + [
        b.ref,
        b.S,
        b.C,
        b.e,
        b.occ,
        b.dm[2],
        None,
        b.r,
    ]
    rc = lib(len(z), *ptr(z, x), 0.0, settings().etemp, *ptr(*inp), E[1] - E[0], *ptr(out, stat))
    if rc:
        raise ValueError(("z", rc, stat))
    b.grad = out[:2]
    b.h, b.etf, b.exact = out[2:]
    b.g = b.grad[1] - b.grad[0]
    b.times.append(time.perf_counter() - t2 - b.times[-1])
    return b
