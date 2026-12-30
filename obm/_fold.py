"""Mixed jets of the metric, normal-ordered Hamiltonian and pair factors."""

import itertools

import numpy as np

from .parameters import settings
from ._jet import Jet


def inner(x, y):
    return x.prod(y, lambda a, b: np.sum(a * b))


class Fold:
    def __init__(self, scf, rank, f, g, s, eri):
        self.scf = scf
        self.r, self.g, self.s = scf.x, g, s
        self.c = scf.o - 3
        self.sel = slice(None) if rank else slice(self.c, self.c + 6)
        self.ax = settings().ax
        for k in (self.c, self.c + 6):
            if 0 < k < scf.n and scf.block[k, k - 1]:
                raise ValueError("Orbital window splits a degenerate block")
        self.atom = np.repeat(np.arange(len(self.r)), np.diff(f))
        self.U = []
        off = 0
        for i, j in itertools.pairwise(f):
            z = int(j - i)
            self.U.append((slice(i, j), eri[off : off + z**4].reshape((z,) * 4)))
            off += z**4
        self.ii, self.jj = np.where(self.atom[:, None] == self.atom)
        self.diag = np.where(self.ii == self.jj)[0]

    def metric(self, S):
        local = S.map(lambda x: x * (self.atom[:, None] == self.atom))
        root = local.root()
        inv = root.inverse()
        return (inv @ S @ inv).root() @ root

    def gamma(self, a, b):
        r = self.r[:, None] - self.r
        da = a[:, None] - a
        db = b[:, None] - b
        G = (np.sum(r * r, axis=2) + (2 / (self.g[:, None] + self.g)) ** 2) ** (-0.5)
        np.fill_diagonal(G, 0)
        x = np.sum(da * r, axis=2)
        y = np.sum(db * r, axis=2)
        return Jet(
            G,
            -(G**3) * x,
            -(G**3) * y,
            3 * G**5 * (x * y) - G**3 * np.sum(da * db, axis=2),
        )

    def jk(self, D, G, a, b):
        def local(d):
            h = np.zeros_like(d)
            for s, v in self.U:
                h[s, s] = a * np.einsum("ijkl,kl->ij", v, d[s, s]) + b * np.einsum(
                    "ijkl,jl->ik", v, d[s, s]
                )
            return h

        g = G.map(lambda x: x[self.atom[:, None], self.atom])
        return (
            D.map(local)
            + a * g.prod(D, lambda x, y: np.diag(x @ y.diagonal()))
            + b * g.prod(D, np.multiply)
        )

    def evaluate(self, a=None, b=None, h=None):
        def jet(v, key):
            return Jet(v, *(getattr(t, key, None) for t in (a, b, h)))

        S = jet(self.s, "s")
        C = jet(self.scf.C, "c")
        e = jet(np.diag(self.scf.e), "e")
        occ = jet(np.diag(self.scf.occ), "occ")
        X = self.metric(S) @ C
        G = self.gamma(
            getattr(a, "x", np.zeros_like(self.r)),
            getattr(b, "x", np.zeros_like(self.r)),
        )
        p = occ - np.diag(2.0 * (np.arange(len(e.v)) < self.c))
        D = X @ p @ X.T
        ax = self.ax
        H = self.jk(D, G, -0.5 * (1 + ax), 0.5 * ax)
        Y = self.jk(D, G, 0.5 * ax, 0.25 - 0.5 * ax)
        off = inner(D, Y) - inner(p, e)
        F = (X.T @ H @ X + e).map(lambda x: x[self.sel, self.sel])
        W = X.map(lambda x: x[:, self.sel])
        B = W.prod(
            W,
            lambda x, y: np.einsum("ki,kj->ijk", x[self.ii], y[self.jj]).reshape(
                x.shape[1] ** 2, -1
            ),
        )
        return off, F, B, G

    def weight(self, B, g, local=True):
        R = np.zeros_like(B)
        if local:
            l = 0
            for s, v in self.U:
                z = v.shape[0] ** 2
                R[:, l : l + z] = B[:, l : l + z] @ v.reshape(z, z)
                l += z
        R[:, self.diag] += B[:, self.diag] @ g[self.atom[:, None], self.atom]
        return R
