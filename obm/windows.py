import numpy as np


def constrained(matrix, o):
    n = matrix.shape[1]
    if matrix.shape != (6, n) or o < 3 or n - o < 3:
        raise ValueError("incompatible active window")
    scores = np.sum(matrix * matrix, axis=0)
    return np.sort(
        np.r_[
            np.argsort(-scores[:o], kind="stable")[:3],
            o + np.argsort(-scores[o:], kind="stable")[:3],
        ]
    ).astype("i")
