"""Cross-implementation, geometric covariance and thermal kernel regression."""

import ctypes as ct

import mpmath as mp
import numpy as np
from full import geom0

from obm import gxtb, model, optimize, single_point
from obm.casci import solve


def close(a, b, threshold=2e-9):
    np.testing.assert_allclose(a, b, atol=threshold, rtol=0)


def signed(a, b):
    close(a, b if np.vdot(a, b) >= 0 else -b)


def test_thermal():
    fn = gxtb.lib.gx_fermi_div
    fn.argtypes = [ct.c_double] * 4
    fn.restype = ct.c_double
    with mp.workdps(100):
        for a, b in [
            (0.0, 0.0),
            (1e-15, 0.0),
            (-0.01, -0.01 + 1e-13),
            (0.001, 0.003),
            (-2.0, 2.0),
            (0.99, 1.0),
            (-1.0, -0.99),
        ]:
            k = 0.0127
            x, y, t = map(mp.mpf, [a, b, k])
            z = (y - x) / (2 * t)
            ref = -(mp.sinh(z) / z if z else 1) / (
                2 * t * mp.cosh(x / (2 * t)) * mp.cosh(y / (2 * t))
            )
            for u, v in [(a, b), (b, a)]:
                np.testing.assert_allclose(
                    fn(u, v, 0.0, k), float(ref), atol=0, rtol=1e-13
                )
    print("sinhc and thermal tails passed")


def test_model_selection():
    z, x = geom0("formaldehyde_0")
    for entry in (single_point, optimize):
        for unknown in ("OBM2", "", None):
            with np.testing.assert_raises_regex(ValueError, "Unknown OBM model.*OBM1"):
                entry(z, x, model=unknown)
    print("unsupported models rejected")


def test_covariance():
    z, x = geom0("formaldehyde_0")
    x = x + np.random.default_rng(812).normal(0, 0.04, x.shape)
    rot, _ = np.linalg.qr(np.random.default_rng(102).normal(size=(3, 3)))
    rot[:, 0] *= np.linalg.det(rot)
    gxtb.tight()
    a = solve(z, x)
    b = model.run(z, x, rank=0, tol=1e-13)
    close(a.E, b.E, 1e-12)
    close(a.grad, b.grad)
    signed(a.h, b.h)
    for method in ["CASCI", "MRCI"]:
        ref = single_point(z, x, method)
        close(ref.g, ref.gradient[1] - ref.gradient[0])
        for p, R, T in [
            (np.arange(len(z)), rot, [0, 0, 0]),
            (np.arange(len(z)), np.eye(3), [1.5, -2, 0.5]),
            (np.array([2, 1, 3, 0]), np.eye(3), [0, 0, 0]),
        ]:
            cur = single_point(z[p], x[p] @ R + T, method, model="OBM1")
            close(cur.energy, ref.energy)
            close(cur.gradient, ref.gradient[:, p] @ R)
            for field in ("h", "nac_exact", "nac_etf"):
                signed(getattr(cur, field), getattr(ref, field)[p] @ R)
        for target in ["seam", "s0"]:
            options = {"model": "OBM1"} if target == "s0" else {}
            status, coords = optimize(z, x, method, target=target, maxiter=2, **options)
            assert status in ("ok", "budget") and np.isfinite(coords).all()
        print(method, "rotation, translation, permutation and optimization passed")
    gxtb.tight(False)


if __name__ == "__main__":
    test_model_selection()
    test_thermal()
    test_covariance()
