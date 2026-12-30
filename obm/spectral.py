from copy import copy

import numpy as np

from .parameters import settings
from . import adj
from .adj import buffers
from .basis import arr


def groups(q):
    return [
        i
        for i in np.split(np.arange(q.n), np.where(np.diff(q.e) >= 1.0e-10)[0] + 1)
        if len(i) > 1
    ]


def blocks(q, b):
    deg = groups(q)
    if not deg:
        return None
    bars = np.zeros_like(b.S)
    for idx in deg:
        for j, i in enumerate(idx):
            for k in idx[j + 1 :]:
                R = np.eye(q.n)
                ii = np.ix_([i, k], [i, k])
                R[ii] = arr([[1.0, -1.0], [1.0, 1.0]]) / np.sqrt(2)
                qr = copy(q)
                qr.C = q.C @ R
                br = buffers(q)
                br.ids[:] = b.ids
                br.U[:] = R.T @ b.U
                adj.forward(qr, br, False)
                br.dm[:] = b.dm
                adj.adjoint(qr, br)
                w = q.occ[i] * (2 - q.occ[i]) * 0.5 / (settings().etemp * 3.166808578545117e-6)
                bars[:, i, k] = bars[:, k, i] = 0.5 * (
                    (br.e[:, i] - br.e[:, k]) - w * (br.occ[:, i] - br.occ[:, k])
                )
    return bars
