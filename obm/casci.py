from ctypes import c_void_p
from types import SimpleNamespace

import numpy as np

from .parameters import settings
from . import adj
from . import gxtb as gx
from .basis import P, arr, atomic, ints


def solve(z, x, target=(), threshold=1e-5, previous=None):
    if gx.lib.gx_pairing() or gx.lib.gx_srobm() or gx.lib.gx_ci_solver() == 2:
        if len(target):
            raise ValueError("this solver does not accept a target window")
        from .model import run

        b = run(z, x, rank=0)
        b.d_nac_etf, b.d_nac_exact = b.etf, b.exact
        return b
    a = gx.run(z, x, gradient=False)
    n = len(a["C"])
    o = round(sum(a["occ"])) // 2
    from ._pairing import canonical

    if canonical(a["eps"], o, 0) != (3, 3):
        if len(target):
            raise ValueError("expanded CASCI does not accept an explicit target")
        from .model import run

        b = run(z, x, rank=0, reference=a)
        b.d_nac_etf, b.d_nac_exact = b.etf, b.exact
        return b
    if previous is not None and len(previous.ids) != 6:
        previous = None
    q = SimpleNamespace(
        n=n,
        na=len(z),
        r=arr(x),
        f=ints(
            np.searchsorted(
                np.repeat(a["shell_atom"], 2 * a["shell_l"] + 1), np.arange(len(z) + 1)
            )
        ),
        g=arr([P[j]["gam"] for j in z]),
        V=np.concatenate([atomic(j) for j in z]),
        C=a["C"],
        e=a["eps"],
        occ=a["occ"],
        o=o,
        energy=a["energy"],
        S=a["S"],
        target=arr(target),
    )
    if q.target.size and (
        q.target.ndim != 2 or q.target.shape[1] != n or len(target) % 2
    ):
        raise ValueError("target")
    if previous is None:
        b = adj.run(q)
    else:
        if len(target):
            raise ValueError("tracking and target selection are mutually exclusive")
        if not np.array_equal(z, previous.atomic_numbers):
            raise ValueError("tracking requires the same atoms and order")
        from .transport import cross

        matrix = (
            previous.active.T @ cross(previous.reference, a, previous.xyz, q.r) @ q.C
        )
        from .windows import constrained

        ids = constrained(matrix, o)
        b = adj.buffers(q)
        b.ids[:] = np.sort(ids)
        b.U[:] = np.eye(n)[:, b.ids]
        b = adj.run(q, b, select=False)
    b.reference = a
    b.active = q.C @ b.U
    b.xyz = q.r.copy()
    b.atomic_numbers = ints(z).copy()
    _, b.gap_core_act, b.gap_act_ext, b.window_crossing_flag = gx.window(
        q.e, o, b.ids, threshold=threshold
    )
    gap = b.E[1] - b.E[0]
    if gap <= 0:
        raise ValueError("undefined NAC")
    from .spectral import blocks

    return response(z, x, a, q, b, blocks(q, b))


def response(z, x, a, q, b, spectral=None):
    from ctypes import c_double, c_int

    gap = b.E[1] - b.E[0]
    gamma = arr(b.U @ b.tdm1.reshape(6, 6) @ b.U.T)
    out = np.empty((5, len(z), 3))
    stats = np.empty((4, 4))
    fn = gx.lib.gx_response
    fn.argtypes = (
        [c_int, c_void_p, c_void_p, c_double, c_double]
        + [c_void_p] * 17
        + [c_double, c_void_p, c_void_p]
    )
    inputs = [a[k] for k in "S D Q H q cn C eps occ".split()] + [
        b.ref,
        b.S,
        b.C,
        b.e,
        b.occ,
        gamma,
        spectral,
        b.r,
    ]
    z = ints(z)
    x = arr(x)
    rc = fn(
        len(z),
        z.ctypes.data,
        x.ctypes.data,
        0.0,
        settings().etemp,
        *[None if t is None else t.ctypes.data for t in inputs],
        gap,
        out.ctypes.data,
        stats.ctypes.data,
    )
    if rc:
        raise ValueError((rc, stats))
    b.translation = np.empty((3, 3))
    gx.lib.gx_translation(c_void_p(b.translation.ctypes.data))
    b.grad = out[:2]
    b.h, b.d_nac_etf, b.d_nac_exact = out[2:]
    b.stats = stats
    return b
