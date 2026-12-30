import sys

import numpy as np
from full import geom0

from obm.model import gx, run



def geometry(name):
    if name == "aziridine":
        z = np.array([6, 6, 7, 1, 1, 1, 1, 1])
        x = (
            np.array(
                [
                    [-0.73, 0, 0],
                    [0.73, 0, 0],
                    [0, 1.25, 0],
                    [-1.22, -0.4, 0.88],
                    [-1.22, -0.4, -0.88],
                    [1.22, -0.4, 0.88],
                    [1.22, -0.4, -0.88],
                    [0.02, 1.8, 0.82],
                ]
            )
            / 0.529177210903
        )
    elif name == "out":
        z = np.array([6, 7, 1, 1, 1])
        x = (
            np.array(
                [
                    [0, 0, 0],
                    [1.27, 0.04, 0.15],
                    [-0.47, 0.92, 0.18],
                    [-0.6, -0.8, -0.32],
                    [1.74, -0.8, 0.4],
                ]
            )
            / 0.529177210903
        )
    else:
        z, x = geom0(name)
    return z, x


def check(name, rank, cartesian=False):
    z, x = geometry(name)
    b = run(z, x, rank=rank, fast=bool(rank), tol=3e-13)
    if rank == 0:
        from obm.casci import solve

        direct = solve(z, x)
        np.testing.assert_allclose(b.E, direct.E, atol=1e-12, rtol=0)
        b.grad = direct.grad
        b.h = direct.h if np.vdot(b.h, direct.h) > 0 else -direct.h
    print(name, b.E, b.res, flush=True)

    def eval0(y):
        a = run(z, y, rank=rank, fast=bool(rank), grad=False, tol=3e-13)
        signs = np.sign(
            np.diag(a.reference["C"].T @ b.reference["S"] @ b.reference["C"])
        )
        if min(signs) < 0:
            from obm.track import phase

            if rank:
                a.roots *= phase(b.n, b.c, signs)
            else:
                for j in range(12):
                    a.roots *= np.where((a.keys >> j) & 1, signs[b.c + j // 2], 1.0)
        ov = b.roots @ a.roots.T
        energies = a.E if rank else solve(z, y).E
        return np.r_[
            energies, (energies[1] - energies[0]) * ov[0, 1] * np.sign(ov[1, 1])
        ]

    if cartesian:
        errors = []
        for v in np.eye(x.size).reshape(-1, *x.shape):
            t = 2.5e-5
            fd = (eval0(x + t * v) - eval0(x - t * v)) / (2 * t)
            analytic = np.r_[b.grad, b.h[None]].reshape(3, -1) @ v.ravel()
            diff = fd - analytic
            errors.append(np.abs(np.r_[diff, diff[1] - diff[0]]))
        maxima = np.max(errors, axis=0)
        print("gradient0 gradient1 h g", maxima, flush=True)
        assert max(maxima) < 1e-6
        return

    for k in range(2):
        v = np.random.default_rng(452 + k).normal(size=x.shape)
        v /= np.linalg.norm(v)
        d = np.r_[b.grad, b.h[None]].reshape(3, -1) @ v.ravel()
        ds = []
        for t in [5e-4, 2.5e-4, 2.5e-5]:
            ds.append((eval0(x + t * v) - eval0(x - t * v)) / (2 * t))
        diff3 = max(abs(ds[-1] - d))
        diff5 = max(abs((4 * ds[1] - ds[0]) / 3 - d))
        print(name, rank, k, diff3, diff5, flush=True)
        assert diff3 < 5e-8 and diff5 < 5e-9


if __name__ == "__main__":
    gx.tight()
    for name in sys.argv[1:]:
        for rank in [0, 1]:
            check(name, rank)
