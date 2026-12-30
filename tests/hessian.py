"""No differentiation by displacements occurs outside this test."""

import sys
import time

import numpy as np
from fastdiff import geometry
from representatives import benzene
from scipy.optimize import brentq, minimize

import obm
from obm import gxtb
from obm._hessian import solve
from obm.api import _inputs
from obm.parameters import parameters


def crossing():
    # Tune one H 1s primitive through zero without changing the parameters.
    # Search adjacent representable coordinates to allow for libm rounding.
    z, x = geometry("formaldehyde_0")

    def coefficient(t):
        x[2, 1] = t
        ref = gxtb.run(z, x, basis_only=True)
        shell = np.flatnonzero(ref["shell_atom"] == 2)[0]
        return ref["prim_coeff"][ref["shell_prim_offset"][shell] + 7]

    for i in range(400):
        x[2, 2] = 0.056 + i * 0.0001
        r = brentq(coefficient, -2.7, -0.9, xtol=1e-16)
        for j in range(-4, 5):
            if coefficient(r + j * np.spacing(r)) == 0:
                return z, x
    raise AssertionError("could not construct the primitive zero crossing")


def check(name, method):
    start = time.monotonic()
    if name == "primitive_zero":
        z, x = crossing()
    else:
        z, x = benzene(True) if name == "benzene_pert" else geometry(name)
    z, x = _inputs(z, x, method, "OBM1")
    param = None
    with parameters(param):
        H = solve(z, x, method == "MRCI", (0, 1), raw=True)
    assert H.shape == (2, x.size, x.size) and H.dtype == np.float64
    skew = np.linalg.norm(H - H.transpose(0, 2, 1), ord=np.inf, axis=(1, 2))
    translation = np.max(abs(H.reshape(2, x.size, -1, 3).sum(axis=2)), axis=(1, 2))
    print(name, method, "skew", skew, "translation", translation, flush=True)
    assert max(skew) < 1.0e-12 and max(translation) < 1.0e-11
    worst = np.zeros(2)
    for i, d in enumerate(np.eye(x.size).reshape(-1, *x.shape)):

        def grad(t, d=d):
            return obm.single_point(z, x + t * d, method, param=param).gradient.reshape(
                2, -1
            )

        h = 5.0e-5
        fd = (grad(-2 * h) - 8 * grad(-h) + 8 * grad(h) - grad(2 * h)) / (12 * h)
        worst = np.maximum(worst, np.max(abs(fd - H[:, :, i]), axis=1))
    print(name, method, "FD", worst, "sec", time.monotonic() - start, flush=True)
    assert max(worst) < 1e-7
    if name == "formaldehyde_0":
        np.testing.assert_allclose(
            obm.hessian(z, x, method, roots=(1,)), H[1:], rtol=0, atol=1e-11
        )


def minimum():
    z = np.array([6, 8, 1, 1])

    def xyz(q):
        a, b, c = q
        return np.array([[0.0, 0, 0], [a, 0, 0], [b, c, 0], [b, -c, 0]])

    def fun(q):
        r = obm.single_point(z, xyz(q))
        g = r.gradient[0]
        return r.energy[0], np.array([g[1, 0], g[2, 0] + g[3, 0], g[2, 1] - g[3, 1]])

    q = minimize(
        fun, [2.29, -1.02, 1.77], jac=True, method="BFGS", options={"gtol": 1e-10}
    ).x
    transform = np.array([xyz(v).ravel() for v in np.eye(3)])
    for _ in range(5):
        x = xyz(q)
        h = obm.hessian(z, x, roots=(0,))[0]
        g = obm.single_point(z, x).gradient[0]
        if abs(g).max() < 1e-10:
            break
        q -= np.linalg.solve(transform @ h @ transform.T, transform @ g.ravel())
    assert abs(g).max() < 1.0e-9
    # Cartesian mass-weighted Hessian, mass unit u.
    m = np.repeat(np.sqrt([12.0, 15.994915, 1.007825, 1.007825]), 3)
    rigid = np.array(
        [np.tile(v, (len(z), 1)).ravel() for v in np.eye(3)]
        + [np.cross(x, v).ravel() for v in np.eye(3)]
    )
    Q = np.linalg.qr((rigid * m).T, mode="complete")[0]
    w = h / np.outer(m, m)
    rigid_err = abs(w @ Q[:, :6]).max()
    vals = np.linalg.eigvalsh(Q[:, 6:].T @ w @ Q[:, 6:])
    print(
        "minimum",
        q,
        "max force",
        abs(g).max(),
        "rigid",
        rigid_err,
        "vibrations",
        vals,
        flush=True,
    )
    assert rigid_err < 1.0e-9 and np.all(vals > 0)


if __name__ == "__main__":
    gxtb.tight()
    for case in sys.argv[1:] or [
        "minimum",
        "formaldehyde_0",
        "ethylene_0",
        "aziridine",
        "out",
        "benzene_pert",
    ]:
        if case == "minimum":
            minimum()
        else:
            for method in ("CASCI", "MRCI"):
                check(case, method)
