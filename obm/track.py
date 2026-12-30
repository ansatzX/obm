import numpy as np

from .mr import V, fn, plan, ptr
from .transport import cross

occ = np.empty(959, np.uint64)
fn("occ", [V, V], None)(plan, *ptr(occ))


def phase(n, c, sign):
    a = np.ones(959)
    for i in range(12):
        a *= np.where(occ >> i & 1, sign[c + i // 2], 1.0)
    return np.concatenate(
        [
            a[:175],
            np.outer(a[175:385], sign[:c]).ravel(),
            np.outer(a[385:595], sign[c + 6 :]).ravel(),
            np.outer(a[595:], np.outer(sign[:c], sign[c + 6 :])).ravel(),
        ]
    )


def order(previous, a, x, c):
    n = len(a["C"])
    o = c + 3
    if previous is None:
        return np.arange(n), None
    if hasattr(previous, "init"):
        ids = previous.ids
        rest = np.setdiff1d(np.arange(n), ids)
        return np.r_[rest[:c], ids, rest[c:]], None
    matrix = (
        previous.reference["C"][:, previous.order].T
        @ cross(previous.reference, a, previous.xyz, x)
        @ a["C"]
    )
    from .windows import constrained

    ids = constrained(matrix[c : c + 6], o)
    rest = np.setdiff1d(np.arange(n), ids)
    ix = np.r_[rest[:c], ids, rest[c:]]
    sign = np.where(np.diag(matrix[:, ix]) < 0, -1.0, 1.0)
    return ix, previous.roots * phase(n, c, sign)
