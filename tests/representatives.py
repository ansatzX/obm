"""Fixed test geometries, coordinates returned in bohr."""

import numpy as np
from fastdiff import geometry


def benzene(perturbed=False):
    a = np.arange(6) * np.pi / 3
    x = np.vstack(
        [
            np.c_[r * np.cos(a), r * np.sin(a), np.zeros(6)]
            for r in (1.395 / 0.529177210903, (1.395 + 1.085) / 0.529177210903)
        ]
    )
    if perturbed:
        x += 0.01 * np.random.default_rng(7).normal(size=x.shape)
    return np.array([6] * 6 + [1] * 6, dtype=np.int32), x


def examples():
    out = {
        name: geometry(name) for name in ("formaldehyde_0", "ethylene_0", "aziridine")
    }
    out["benzene_0"] = benzene()
    out["butadiene_0"] = (
        np.array([6] * 4 + [1] * 6),
        np.array(
            [
                [-1.85, -0.35, 0],
                [-0.65, 0.35, 0],
                [0.65, -0.35, 0],
                [1.85, 0.35, 0],
                [-2.78, 0.20, 0],
                [-1.88, -1.43, 0],
                [-0.62, 1.43, 0],
                [0.62, -1.43, 0],
                [1.88, 1.43, 0],
                [2.78, -0.20, 0],
            ]
        )
        / 0.529177210903,
    )
    a = 1.4 * np.sqrt(3)
    c = np.array(
        [[0, -0.7, 0], [0, 0.7, 0]]
        + [[x, y, 0] for y in (-1.4, 1.4) for x in (-a / 2, a / 2)]
        + [[x, y, 0] for x in (-a, a) for y in (-0.7, 0.7)]
        + [[x, y, 0] for y in (-2.8, 2.8) for x in (-a / 2, a / 2)]
        + [[0, -3.5, 0], [0, 3.5, 0]]
    )
    h = []
    for r in c:
        d = np.linalg.norm(c - r, axis=1)
        adj = c[(d > 0.1) & (d < 1.6)]
        if len(adj) == 2:
            v = (adj - r).sum(axis=0)
            h.append(r - 1.085 * v / np.linalg.norm(v))
    assert len(h) == 10
    out["pyrene_0"] = (
        np.array([6] * 16 + [1] * 10),
        np.vstack([c, h]) / 0.529177210903,
    )
    return out
