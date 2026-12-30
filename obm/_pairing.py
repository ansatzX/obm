"""History-free regularized pair densities and their spectral pullbacks."""

import time
import numpy as np
from ._response import Fermi
from .parameters import settings
from . import gxtb
from .mr import ptr


def sym(a):
    return (a + a.T) * 0.5


def root(a):
    w, v = np.linalg.eigh(sym(a))
    if w[0] <= 0:
        raise ValueError("singular metric")
    d = np.sqrt(w)
    return (v * d) @ v.T, lambda b: v @ ((v.T @ sym(b) @ v) / (d[:, None] + d)) @ v.T


def eig(a, cut, reverse):
    w, u = np.linalg.eigh(sym(a))
    if reverse:
        w, u = w[::-1], u[:, ::-1]
    if 0 < cut < len(w) and abs(w[cut] - w[cut - 1]) < 1e-10:
        raise ValueError("degenerate mokit active boundary")

    def pull(du, internal=False):
        diff = w - w[:, None]
        side = np.arange(len(w)) < cut
        keep = abs(diff) >= 1e-10
        if not internal:
            keep &= side[:, None] != side
        return (
            u @ sym(np.divide(u.T @ du, diff, out=np.zeros_like(a), where=keep)) @ u.T
        )

    return u, pull


def gram(a, b):
    return a.reshape(len(a), -1) @ b.reshape(len(b), -1).T


# Absolute in Ha for energy order, dimensionless for pair scores.
SHELL_TOL = 5e-6


def shell(values, tol=SHELL_TOL):
    """Input is sorted from frontier outwards. Never split an adjacent tie."""
    k = 3
    while k < len(values) and abs(values[k] - values[k - 1]) <= tol:
        k += 1
    return k


def sizes(ko, kv, rank):
    if (ko, kv) != (3, 3):
        if rank:
            raise ValueError(f"MRCI requires 3+3; active boundary needs {ko}+{kv}")
        if ko + kv > 8:
            raise ValueError(f"complete shell {ko}+{kv} exceeds eight active orbitals")
    return ko, kv


def canonical(e, o, rank):
    return sizes(shell(e[:o][::-1], 1e-4), shell(e[o:], 1e-4), rank)


class Pairing:
    def __init__(self, p, c, rank=0):
        f, r, g, S, C, e, occ, eri, ec, F, B, R = p
        n = len(e)
        o = c + 3
        if e[o] - e[o - 1] < 1e-10:
            raise ValueError("degenerate occupied/virtual split")
        if gxtb.lib.gx_pairing() and (o * (n - o)) ** 2 > 32000000:
            raise ValueError("pair density exceeds workspace limit")
        self.p = p
        self.c = c
        self.o = o
        self.rank = rank
        self.paired = bool(gxtb.lib.gx_pairing())
        self.sr = bool(gxtb.lib.gx_srobm())
        self.atom = a = np.repeat(np.arange(len(r)), np.diff(f))
        same = self.same = a[:, None] == a
        self.ii, self.jj = np.where(same)
        self.diag = np.flatnonzero(self.ii == self.jj)
        self.local = []
        off = 0
        for l, h in zip(f[:-1], f[1:]):
            z = int(h - l)
            self.local.append((slice(l, h), eri[off : off + z**4].reshape((z,) * 4)))
            off += z**4
        self.dr = r[:, None] - r
        distance = np.sum(self.dr**2, axis=2) + (2 / (g[:, None] + g)) ** 2
        self.G = G = distance**-0.5
        self.radial = G**3
        np.fill_diagonal(self.radial, 0)
        if self.sr:
            weight, chain = np.empty_like(G), np.empty_like(G)
            kernel = gxtb.lib.gx_sr_kernel
            kernel.restype = None
            radius = np.sqrt(distance)
            kernel(G.size, *ptr(radius, weight, chain))
            G *= weight
            self.radial *= chain
            self.local = [(s, v * weight[i, i]) for i, (s, v) in enumerate(self.local)]
            p[7] = np.concatenate([v.ravel() for _, v in self.local])
        np.fill_diagonal(G, 0)
        self.g = G[a[:, None], a]
        A, self.da = root(S * same)
        self.inv = inv = np.linalg.inv(A)
        H, self.dh = root(inv @ S @ inv)
        self.A, self.H = A, H
        self.X = X = H @ A @ C
        start = time.perf_counter()
        if self.paired:
            U = self.select(X, e, occ, o)
        else:
            self.ko, self.kv = canonical(e, o, rank)
            self.fermi = Fermi(e, o, settings().etemp * 3.166808578545117e-6)
            U = np.eye(n)
        self.U = U
        self.c = c = o - self.ko
        self.seconds = time.perf_counter() - start
        Y = self.Y = X @ U
        Dc = Y[:, :c] @ Y[:, :c].T
        D = self.D = (X * occ) @ X.T - 2 * Dc
        ax = settings().ax
        self.ab = (-0.5 * (1 + ax), 0.5 * ax)
        self.de = (0.5 * ax, 0.25 - 0.5 * ax)
        if self.sr:
            # No extra one-body correction. The scalar shift uses -L/2.
            self.ab = (-1.0, 0.5)
            self.de = (0.5, -0.25)
        L = self.jk(D, *self.ab)
        offset = self.jk(D, *self.de)
        self.L = L
        self.offset = offset
        ec[0] += np.sum(D * offset) - occ @ e + 2 * e @ np.sum(U[:, :c] ** 2, axis=1)
        F[:] = Y.T @ L @ Y + U.T @ (e[:, None] * U)
        B[:] = self.pairs(Y, Y)
        R[:] = self.weight(B)
        self.xg = np.r_[Y.ravel(), G.ravel()]

    def pairs(self, x, y):
        return np.einsum("ki,kj->ijk", x[self.ii], y[self.jj], order="C")

    def weight(self, b):
        out = np.empty_like(b)
        k = 0
        for s, v in self.local:
            z = len(v) ** 2
            out[..., k : k + z] = b[..., k : k + z] @ v.reshape(z, z)
            k += z
        out[..., self.diag] += b[..., self.diag] @ self.g
        return out

    def jk(self, d, a, b):
        h = a * np.diag(self.g @ d.diagonal()) + b * self.g * d
        for s, v in self.local:
            h[s, s] += a * np.einsum("ijkl,kl->ij", v, d[s, s]) + b * np.einsum(
                "ijkl,jl->ik", v, d[s, s]
            )
        return h

    def select(self, X, e, occ, o):
        v = len(e) - o
        B = self.B = self.pairs(X[:, :o], X[:, o:]).reshape(o * v, -1)
        self.R = R = self.weight(B)
        d = e[o:] - e[:o, None]
        gap = self.gap = d.ravel()[:, None] + d.ravel()
        scale = self.scale = 1 / np.sqrt(gap**2 + 0.15**2)
        t = self.t = ((B @ R.T) * scale).reshape(o, v, o, v)
        u = self.spin = 2 * t - t.swapaxes(1, 3)
        self.fermi = f = Fermi(e, o, settings().etemp * 3.166808578545117e-6)
        y = e - f.mu
        den = y * y + 0.08**2
        beta = 0.00025
        front = occ * (2 - occ) + beta / den
        self.slope = -2 * beta * y / den**2
        U = np.zeros_like(X)
        occupied = gram(u, t) + np.diag(front[:o])
        virtual = gram(u.swapaxes(0, 1), t.swapaxes(0, 1)) + np.diag(front[o:])
        self.scores = np.r_[
            np.linalg.eigvalsh(sym(occupied)), np.linalg.eigvalsh(sym(virtual))[::-1]
        ]
        self.ko, self.kv = sizes(
            shell(self.scores[:o][::-1]), shell(self.scores[o:]), self.rank
        )
        U[:o, :o], self.do = eig(occupied, o - self.ko, False)
        U[o:, o:], self.dv = eig(virtual, self.kv, True)
        return U

    def pair_back(self, b, x, y):
        dx = np.zeros_like(x)
        dy = np.zeros_like(y)
        k = 0
        for s, v in self.local:
            z = len(v)
            block = b[..., k : k + z * z].reshape(x.shape[1], y.shape[1], z, z)
            dx[s] = np.einsum("ijab,bj->ai", block, y[s])
            dy[s] = np.einsum("ijab,ai->bj", block, x[s])
            k += z * z
        return dx, dy

    def select_back(self, du, internal):
        if not self.paired:
            return tuple(np.zeros_like(du) for _ in range(4))
        o = self.o
        X = self.X
        e, occ = self.p[5:7]
        po = self.do(du[:o, :o], internal)
        pv = self.dv(du[o:, o:], internal)
        u = self.spin
        # The exchange permutation commutes with contraction on i. For
        # the virtual Gram use simultaneous (ia)<->(jb) symmetry.
        dt = 2 * (
            (po @ u.reshape(o, -1)).reshape(u.shape)
            + np.einsum("ac,icjb->iajb", pv, u, optimize=True)
        )
        dg = dt.reshape(self.scale.shape) * self.scale
        b = (dg + dg.T) @ self.R
        q = self.B[:, self.diag]
        g = q.T @ dg @ q
        dx = np.column_stack(
            self.pair_back(b.reshape(o, len(e) - o, -1), X[:, :o], X[:, o:])
        )
        z = np.zeros_like(X)
        z[:o, :o] = po
        z[o:, o:] = pv
        de = sym(z * self.slope)
        de -= np.diag(self.fermi.normal * np.trace(de))
        dn = z * (2 - occ[:, None] - occ)
        # Derivative of regularized denominator within equal-energy blocks.
        a = (-dg * self.gap * self.scale).reshape(u.shape)
        t = self.t
        de[:o, :o] -= sym(
            gram(a, t) + gram(a.transpose(2, 3, 0, 1), t.transpose(2, 3, 0, 1))
        )
        de[o:, o:] += sym(
            gram(a.swapaxes(0, 1), t.swapaxes(0, 1))
            + gram(a.swapaxes(0, 3), t.swapaxes(0, 3))
        )
        return dx, de, dn, g

    def pull(self, dm, pair, delta, gap, raw=False):
        f, r, _, S, C, e, occ, _, ec, F, B, R = self.p
        X, Y, U, D, c = self.X, self.Y, self.U, self.D, self.c
        m = sym(dm)
        T = Y @ m @ Y.T

        def direct(x, y, a, b):
            return a * np.outer(x.diagonal(), y.diagonal()) + b * x * y

        dg = direct(T, D, *self.ab)
        dd = self.jk(T, *self.ab)
        dx = np.zeros_like(X)
        dn = X.T @ dd @ X
        de = U @ m @ U.T - delta * np.diag(occ) + 2 * delta * U[:, :c] @ U[:, :c].T
        dg += delta * direct(D, D, *self.de)
        dd += 2 * delta * self.offset
        dn += X.T @ (dd - self.jk(T, *self.ab)) @ X - delta * np.diag(e)
        dx += 2 * (dd @ X) * occ
        dy = 2 * self.L @ Y @ m
        dy[:, :c] -= 4 * dd @ Y[:, :c]
        l, h = self.pair_back(pair[0], Y, Y)
        dy += l + h
        q = B[..., self.diag].reshape(-1, len(e))
        dg += 0.5 * q.T @ pair[1][..., self.diag].reshape(q.shape)
        dx += dy @ U.T
        du = X.T @ dy + 2 * e[:, None] * U @ m
        du[:, :c] += 4 * delta * e[:, None] * U[:, :c]
        if not raw:
            du += gap * U @ dm
        sx, se, sn, sg = self.select_back(du, raw)
        dx += sx
        de += se
        dn += sn
        dg += sg
        mat = np.zeros_like(self.G)
        np.add.at(mat, (self.atom[:, None], self.atom), dg)
        dr = -np.einsum("ij,ijk->ik", (mat + mat.T) * self.radial, self.dr)
        A, H, J = self.A, self.H, self.inv
        dc = A @ H @ dx
        dh = self.dh(dx @ (A @ C).T)
        da = H @ dx @ C.T - 2 * J @ dh @ J @ S @ J
        ds = J @ dh @ J + self.da(da) * self.same
        block = sym(de + dn * self.fermi.d)
        return ds, dc, de.diagonal(), dn.diagonal(), dr, block


def coupled_retry(b, z, x, inp, out, stat, gap):
    """Solve the total transition response if split transport is ill-conditioned.

    Combine the gap-scaled orbital connection with the Hamiltonian adjoint
    before the canonical eigenvalue differences are formed. Use the same
    native residual tests and preserve the AO ket term in the lab frame.
    """
    from .mr import I, V, D
    from .basis import arr

    if not gap > 0:
        raise ValueError("nonpositive pair gap")
    back = gxtb.lib.gx_pullback_block
    back.argtypes = [I, V, V, D, D] + [V] * 9 + [D] + [V] * 8
    args = inp[:9]
    blocks = inp[-2]
    for k in range(3):
        gamma = None
        if k == 2:
            gamma = arr(gap * b.dm[k])
            gxtb.lib.gx_etf_output(V(out[3].ctypes.data))
        tail = [
            b.S[k],
            b.C[k],
            b.e[k],
            b.occ[k],
            gamma,
            None if blocks is None else blocks[k],
            out[k],
            stat[k],
        ]
        rc = back(
            len(z),
            *ptr(z, x),
            0.0,
            settings().etemp,
            *ptr(*args),
            b.ref[k],
            *ptr(*tail),
        )
        if rc:
            return rc
        out[k] += b.r[k]
    out[4] = out[2] / gap
    out[3] += b.r[2]
    out[3] -= out[3].mean(axis=0)
    out[3] /= gap
    return 0
