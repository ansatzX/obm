import ctypes as ct
import functools
import itertools as it

import numpy as np
from full import geom0

from obm._native import LIB_DIR
from obm.model import I, V, gx, ints, ptr, run

phys = ct.CDLL(str(LIB_DIR / "physical.so")).physical
phys.argtypes = [I] * 3 + [V] * 3 + [I] + [V] * 4 + [I, V]


@functools.lru_cache(None)
def spin(s):
    masks = sorted(sum(1 << i for i in p) for p in it.combinations(range(s), s // 2))
    A = np.array(
        [
            [s / 2 if i == j else float((i ^ j).bit_count() == 2) for i in masks]
            for j in masks
        ]
    )
    e, T = np.linalg.eigh(A)
    return T[:, abs(e) < 1e-9]


def verify(name, rank):
    z, x = geom0(name)
    a = run(z, x, rank, False, 1.0e-13, fast=(rank == 1))
    n, c = a.n, a.c
    sets = [sum(1 << i for i in p) for p in it.combinations(range(0, 2 * n, 2), c + 3)]
    grp = {}
    for i in sets:
        for j in sets:
            d = i + 2 * j
            if (
                2 * c - (d & ((1 << (2 * c)) - 1)).bit_count() > rank
                or (d >> (2 * c + 12)).bit_count() > rank
            ):
                continue
            grp.setdefault((i & j, i ^ j), []).append(d)
    det = sorted(it.chain.from_iterable(grp.values()))
    idx = {d: i for i, d in enumerate(det)}
    U = np.zeros((len(det), 14))
    col = np.empty(len(det), np.int32)
    length = col.copy()
    m0 = 0
    for (_, s), lst in grp.items():
        A = spin(s.bit_count())
        h = A.shape[1]
        ix = [idx[d] for d in sorted(lst)]
        U[ix, :h] = A
        col[ix] = m0
        length[ix] = h
        m0 += h
    assert m0 == a.dim and a.nd == (m0 if rank == 1 else len(det))
    E = np.zeros(2)
    det = ints(det)
    assert not phys(
        n,
        c,
        a.p[-1].shape[-1],
        *ptr(*a.p[-3:]),
        len(det),
        *ptr(det, col, length, U),
        m0,
        *ptr(E),
    )
    print(name, rank, m0, E + a.p[-4], E + a.p[-4] - a.E, flush=True)
    assert abs(E + a.p[-4] - a.E).max() < 1e-12


gx.tight()
for name, k in [
    ("ammonia_0", 1),
    ("ammonia_0", 2),
    ("formaldehyde_0", 1),
    ("ethylene_0", 1),
]:
    verify(name, k)
