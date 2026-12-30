"""Implicit first and mixed derivatives of the finite-temperature SCF."""

from types import SimpleNamespace

import numpy as np
from scipy.linalg import lu_factor, lu_solve

from . import gxtb as gx
from .mr import I, V, ptr
from .parameters import settings

gx.lib.gx_mixed.argtypes = [I, V, I] + [V] * 8


def sym(x):
    return x + x.T


class Fermi:
    """Matrix derivatives within unsplit equal-energy blocks."""

    def __init__(self, e, count, k):
        if k <= 0:
            raise ValueError("Positive electronic temperature required")
        mu = (e[count - 1] + e[count]) / 2
        sign = np.where(np.arange(len(e)) < count, -1.0, 1.0)
        for _ in range(160):
            y = (e - mu) / k
            t = np.exp(-abs(y))
            w = np.exp(max(0.0, min(-y[count - 1], y[count])) - abs(y)) / (1 + t) ** 2
            # Occupied holes versus virtual electrons. Log scaling retains
            # the normalized thermal direction even for a very cold gap.
            res = sign * np.where(sign * y >= 0, w * (1 + t), 1 / (1 + t))
            step = k * res.sum() / w.sum()
            mu -= step
            if abs(step) < 2e-15:
                break
        else:
            raise ArithmeticError("Fermi level")
        self.mu = mu
        self.normal = w / w.sum()
        self.d = -2 * t / (1 + t) ** 2 / k
        self.curve = -np.tanh(y / 2) / k

    def tangent(self, de):
        dm = self.normal @ de.diagonal()
        u = de - np.eye(len(de)) * dm
        return self.d[:, None] * u, u

    def mixed(self, de, a, b):
        return self.tangent(de + self.curve[:, None] * (a @ b + b @ a) / 2)[0]


class Reference:
    def __init__(self, z, x, ref):
        self.z, self.x = z, x
        self.C, self.e, self.occ = (ref[k] for k in ("C", "eps", "occ"))
        self.n = n = len(self.e)
        self.P = np.ascontiguousarray((self.C * self.occ) @ self.C.T)
        self.o = round(sum(self.occ) / 2)
        self.fermi = Fermi(self.e, self.o, settings().etemp * 3.166808578545117e-6)
        self.gap = self.e[None, :] - self.e[:, None]
        self.block = abs(self.gap) < 1e-10
        self.div = np.divide(
            1.0, self.gap, out=np.zeros_like(self.gap), where=~self.block
        )
        self.tri = np.tril_indices(n)
        l = len(self.tri[0])
        self.K = np.empty((l, n, n))
        s, self.F, _ = self.fixed(kernel=self.K, index=0)
        if (
            np.max(abs(s - ref["S"])) > 1e-11
            or np.max(abs(self.C.T @ self.F @ self.C - np.diag(self.e))) > 5e-9
        ):
            raise ArithmeticError("Fixed-density reference mismatch")
        # Once factored, this Jacobian serves every tangent and ordered pair.
        mat = np.empty((l, l))
        for j, f in enumerate(self.K):
            mat[:, j] = self.bare(np.zeros_like(f), f).p[self.tri]
        self.lu = lu_factor(np.eye(l) - mat)

    def fixed(self, xa=None, xb=None, pa=None, pb=None, kernel=None, index=3):
        n = self.n
        buf = np.empty((4, 2 * n * n + 1))
        args = [
            None if x is None else np.ascontiguousarray(x, dtype=float)
            for x in (self.x, self.P, xa, xb, pa, pb, buf, kernel)
        ]
        rc = gx.lib.gx_mixed(len(self.z), self.z.ctypes.data, n, *ptr(*args))
        if rc:
            raise ArithmeticError(("fixed jet", rc))
        s, f = buf[index, :-1].reshape(2, n, n)
        return s, f, buf[index, -1]

    def bare(self, s, f, a=None, b=None):
        C = self.C
        B = C.T @ s @ C
        A = C.T @ f @ C
        r = A - B * self.e
        norm = B
        if a is not None:
            # Group the two product-rule terms before applying orbital
            # denominators. A tiny splitting amplifies roundoff in this RHS.
            norm = B + (a.u.T @ b.u + b.u.T @ a.u) + sym(a.B @ b.u + b.B @ a.u)

            def cross(x, y):
                return x.A @ y.u - (x.B @ y.u) * self.e - (x.B + x.u) @ y.e

            r += cross(a, b) + cross(b, a)
        u = self.div * r - 0.5 * self.block * norm
        # Parallel transport in a degenerate block keeps its entire matrix
        # perturbation. No division by an internal level splitting.
        de = self.block * r
        dc = C @ u
        if a is None:
            dn, thermal = self.fermi.tangent(de)
        else:
            dn = self.fermi.mixed(de, a.thermal, b.thermal)
            thermal = None
        p = sym((dc * self.occ) @ C.T) + C @ dn @ C.T
        if a is not None:
            p += ((a.c * self.occ) @ b.c.T + (b.c * self.occ) @ a.c.T) + sym(
                (a.c @ b.occ + b.c @ a.occ) @ C.T
            )
        return SimpleNamespace(
            A=A, B=B, u=u, e=de, c=dc, occ=dn, p=p, s=s, thermal=thermal
        )

    def solve(self, x, y=None):
        if y is None:
            s, f, _ = self.fixed(xa=x, index=1)
            a = b = None
        else:
            a, b = x, y
            s, f, energy = self.fixed(a.x, b.x, a.p, b.p)
        rhs = self.bare(s, f, a, b).p[self.tri]
        dp = lu_solve(self.lu, rhs)
        f += np.einsum("k,kij->ij", dp, self.K)
        t = self.bare(s, f, a, b)
        if np.max(abs(t.p[self.tri] - dp)) > 2e-11:
            raise ArithmeticError("SCF response residual")
        if y is None:
            t.x = x
        else:
            entropy = -(self.e - self.fermi.mu) @ t.occ.diagonal() - np.sum(
                a.thermal * b.occ.T
            )
            t.energy = energy + np.sum(self.F * t.p) + entropy
        return t
