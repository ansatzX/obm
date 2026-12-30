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
    reference=None,
):
    if fast and rank != 1:
        raise ValueError("projected solver uses FOCI")
    t0 = time.perf_counter()
    z = ints(z)
    x = arr(x)
    a = gx.run(z, x, gradient=False) if reference is None else reference
    n = len(a["eps"])
    c = round(sum(a["occ"])) // 2 - 3
    if n > 500 or c < 0 or c + 6 > n:
        raise ValueError("unsupported MRCI orbital dimensions")
    f = ints(
        np.searchsorted(
            np.repeat(a["shell_atom"], 2 * a["shell_l"] + 1), np.arange(len(z) + 1)
        )
    )
    from ._pairing import canonical
    from . import _dense

    solver = gx.lib.gx_ci_solver()
    paired = gx.lib.gx_pairing() or gx.lib.gx_srobm()
    if not gx.lib.gx_pairing():
        paired = paired or canonical(a["eps"], c + 3, rank) != (3, 3)
    size = 6
    if paired:
        previous = warm = None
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
    if paired:
        from ._pairing import Pairing

        selector = Pairing(p, c, rank)
        c = selector.c
        size = selector.ko + selector.kv
        XG = selector.xg
    else:
        map0([None, XG] + [None] * 5, 0)
    if size != 6:
        ci = _dense.Expanded(c, selector.ko, selector.kv, p)
    else:
        ci = m.Fast(c, p, XG) if fast else m.CI(c, *p[-3:], rank)
    E = np.zeros(2)
    roots = np.zeros((2, ci.d))
    stats = np.zeros(5)
    if warm is not None:
        roots[:] = warm
    t1 = time.perf_counter()
    rc = 0
    if size != 6:
        E, roots, stats = ci.solve(solver == 2, tol, cap, steps)
    elif not rank and solver != 2:
        E, roots, stats = _dense.six(ci, p, c)
    elif rank and solver == 1:
        raise ValueError("MRCI requires ci_solver=auto or davidson")
    else:
        rc = solveci(ci.ctx, cap, steps, tol, *ptr(E, roots, stats), warm is not None)
    t2 = time.perf_counter()
    if rc:
        raise ValueError(("Davidson", rc, stats, E))
    b = SimpleNamespace(
        order=ix,
        ids=ix[c : c + size],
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
    if paired:
        b.U = selector.U
        b.scores = getattr(selector, "scores", a["eps"])
        b.ko = selector.ko
        b.selector_seconds = selector.seconds
        b.active = a["C"] @ b.U[:, c : c + size]
    if not grad:
        return b
    b.ref = arr([1.0, 1.0, 0.0])
    b.S = np.empty((3, n, n))
    b.C = np.empty_like(b.S)
    b.e = np.empty((3, n))
    b.occ = np.empty_like(b.e)
    b.r = np.empty((3, len(z), 3))
    b.dm = np.zeros_like(b.S)
    spectral = None
    if paired and np.any(np.diff(a["eps"]) < 1.0e-10):
        spectral = np.zeros_like(b.S)
    for k, (l, r) in enumerate([(0, 0), (1, 1), (0, 1)]):
        pair = np.zeros((2, n, n, t))
        if size != 6:
            ci.densities(roots[l], roots[r], b.dm[k], pair)
            rc = 0
        else:
            rc = m.apply(ci.ctx, *ptr(roots[r], roots[l], b.dm[k], pair))
        if rc:
            raise RuntimeError(("RDM", rc))
        if paired:
            args = b.dm[k], pair, b.ref[k], (E[1] - E[0]) if k == 2 else 0.0
            b.S[k], b.C[k], b.e[k], b.occ[k], b.r[k], block = selector.pull(*args)
            if spectral is not None:
                spectral[k] = block
            if k == 2:
                raw = selector.pull(*args, raw=True)
            b.dm[k] = b.U @ b.dm[k] @ b.U.T
            continue
        map0(
            [b.dm[k], pair, b.S[k], b.C[k], b.e[k], b.occ[k], b.r[k]],
            b.ref[k],
        )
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
        None if spectral is None else arr(spectral[:, inv, :][:, :, inv]),
        b.r,
    ]
    rc = lib(
        len(z),
        *ptr(z, x),
        0.0,
        settings().etemp,
        *ptr(*inp),
        E[1] - E[0],
        *ptr(out, stat),
    )
    if paired and rc in (4, 5, 6):
        from ._pairing import coupled_retry

        rc = coupled_retry(b, z, x, inp, out, stat, E[1] - E[0])
    if rc:
        raise ValueError(("z", rc, stat))
    b.grad = out[:2]
    b.h, b.etf, b.exact = out[2:]
    if paired:
        back = gx.lib.gx_pullback_block
        back.argtypes = [I, V, V, D, D] + [V] * 9 + [D] + [V] * 8
        h = np.empty_like(x)
        ds, dc, de, dn, dr, blk = raw
        inputs = inp[:9]
        tail = [
            arr(ds),
            arr(dc),
            arr(de),
            arr(dn),
            None,
            arr(blk) if spectral is not None else None,
            h,
            stat,
        ]
        rc = back(
            len(z), *ptr(z, x), 0.0, settings().etemp, *ptr(*inputs), 0.0, *ptr(*tail)
        )
        if rc:
            raise ValueError(("pair response", rc))
        b.h = h + dr
    b.g = b.grad[1] - b.grad[0]
    b.times.append(time.perf_counter() - t2 - b.times[-1])
    return b
