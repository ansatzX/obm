"""Spin-pure CAS diagonalization. All energies here exclude the scalar shift."""

from functools import lru_cache
from math import comb
from collections import defaultdict

import numpy as np
from scipy import sparse
from scipy.linalg import eigh

from . import basis


@lru_cache(None)
def spin_strings(n, k):
    """One-spin excitation matrices and the null space of S+ at Ms=0."""
    strings = [i for i in range(1 << n) if i.bit_count() == k]
    index = {bits: i for i, bits in enumerate(strings)}
    d = len(strings)
    T = np.zeros((n, n, d, d))
    groups = defaultdict(list)
    labels = []
    signs = []
    for i, a in enumerate(strings):
        for q in range(n):
            if not a >> q & 1:
                continue
            b = a ^ (1 << q)
            for p in range(n):
                if b >> p & 1:
                    continue
                phase = (b % (1 << p)).bit_count() + (b % (1 << q)).bit_count()
                T[p, q, index[b | (1 << p)], i] = (-1) ** phase
        for j, b in enumerate(strings):
            groups[a & b, a | b].append((i * d + j, a | (b << n)))
            labels.append(
                sum(((a >> l & 1) + 2 * (b >> l & 1)) << (2 * l) for l in range(n))
            )
            signs.append(
                (-1) ** sum((b % (1 << l)).bit_count() for l in range(n) if a >> l & 1)
            )
    # S+ preserves the pattern of empty, singly and doubly occupied orbitals.
    rows = []
    cols = []
    data = []
    count = 0
    for group in groups.values():
        raised = {}
        for j, (_, bits) in enumerate(group):
            for p in range(n):
                if bits >> p & 1 or not bits >> (p + n) & 1:
                    continue
                dest = bits ^ (1 << p) ^ (1 << (p + n))
                vec = raised.setdefault(dest, np.zeros(len(group)))
                vec[j] = (-1) ** ((bits >> p) % (1 << n)).bit_count()
        if raised:
            M = np.array(list(raised.values()))
            w, V = np.linalg.eigh(M.T @ M)
            U = V[:, w < 1.0e-8]
        else:
            U = np.eye(len(group))
        for i, (row, _) in enumerate(group):
            rows.extend([row] * U.shape[1])
            cols.extend(range(count, count + U.shape[1]))
            data.extend(U[i])
        count += U.shape[1]
    if count != d * d - comb(n, k - 1) * comb(n, k + 1):
        raise RuntimeError("invalid singlet dimension")
    S = sparse.csr_matrix((data, (rows, cols)), shape=(d * d, count))
    return T, S, np.asarray(labels, dtype=np.uint64), np.array(signs)


def davidson(H, tol, cap, steps):
    """Two-root block Davidson in a spin-adapted basis, with thick restart."""
    if cap < 8 or steps < 1 or not np.isfinite(tol) or tol <= 0:
        raise ValueError("invalid Davidson limits")
    diag = H.diagonal()
    # Include components in all symmetry sectors even on planar geometries.
    X = np.random.default_rng(0).normal(size=(len(diag), 6)) * 1e-3
    X[np.argsort(diag)[:6], np.arange(6)] += 1
    V = np.linalg.qr(X)[0]
    W = H @ V
    for _ in range(steps):
        E, Q = eigh(V.T @ W, subset_by_index=(0, 1))
        Y = V @ Q
        R = W @ Q - Y * E
        errors = np.linalg.norm(R, axis=0)
        if max(errors) <= tol:
            return E, Y
        if V.shape[1] + 2 > cap:
            V = np.linalg.qr(Y)[0]
            W = H @ V
        den = diag[:, None] - E
        X = R / np.where(abs(den) < 1e-6, 1e-6, den)
        X = X[:, errors > tol]
        for _ in range(2):
            X -= V @ (V.T @ X)
        A, s, _ = np.linalg.svd(X, full_matrices=False)
        A = A[:, s > 1e-15]
        if not A.size:
            break
        V = np.column_stack((V, A))
        W = np.column_stack((W, H @ A))
    raise ValueError("expanded Davidson did not converge", errors)


class Expanded:
    """CAS in alpha-major order internally, interleaved spin labels externally."""

    def __init__(self, c, k, v, p):
        self.s = s = slice(c, c + k + v)
        self.n = n = k + v
        self.T, self.S, self.key, self.sign = spin_strings(n, k)
        self.d, self.cs = self.S.shape
        self.B, self.R = [x[s, s].reshape(n * n, -1) for x in p[-2:]]
        self.f = p[-3][s, s]
        self.V = self.B @ self.R.T

    def solve(self, iterative=False, tol=1e-11, cap=64, steps=200):
        n, T = self.n, self.T
        d = T.shape[-1]
        A = T.reshape(n * n, -1)
        h = self.f - 0.5 * np.einsum("pqqs->ps", self.V.reshape((n,) * 4))
        one = (h.ravel() @ A).reshape(d, d)
        one += (
            0.5 * T.transpose(2, 0, 1, 3).reshape(d, -1) @ (self.V @ A).reshape(-1, d)
        )
        I = sparse.eye(d)
        H = sparse.kron(one, I) + sparse.kron(I, one)
        # Unlike-spin interaction in the two string indices.
        idx = np.flatnonzero(A.any(axis=0))
        X = A[:, idx]
        i, j = divmod(idx, d)
        cross = sparse.csr_matrix(
            (
                (X.T @ self.V @ X).ravel(),
                ((i[:, None] * d + i).ravel(), (j[:, None] * d + j).ravel()),
            ),
            shape=H.shape,
        )
        H = (H + cross).tocsr()
        M = (self.S.T @ H @ self.S).tocsr()
        if iterative:
            E, Q = davidson(M, tol, cap, steps)
        else:
            E, Q = eigh(M.toarray(), driver="evr", subset_by_index=(0, 1))
        roots = self.S @ Q
        residual = np.linalg.norm(H @ roots - roots * E, axis=0)
        if max(residual) > 1e-9:
            raise RuntimeError(
                "expanded singlet residual", residual, abs(M - M.T).max(), self.cs
            )
        return (
            E,
            np.ascontiguousarray(roots.T * self.sign),
            np.r_[residual, 0.0, 0.0, 0.0],
        )

    def densities(self, left, right, dm, pair):
        n, s, T = self.n, self.s, self.T
        d = T.shape[-1]

        def apply(v):
            return T @ v + v @ T.swapaxes(-1, -2)

        L, R = [(x * self.sign).reshape(d, d) for x in (left, right)]
        Y = apply(R)
        gamma = dm[s, s] = np.einsum("ij,pqij->pq", L, Y)
        two = apply(L).swapaxes(0, 1).reshape(n * n, -1) @ Y.reshape(n * n, -1).T
        two -= np.einsum("ps,qr->pqrs", gamma, np.eye(n)).reshape(two.shape)
        for out, factor in zip(pair, (self.R, self.B)):
            out[s, s] = (two @ factor).reshape(n, n, -1)


def six(ci, p, c):
    """Use the native 175-CSF solver and restore determinant phases."""
    s = slice(c, c + 6)
    B, R = [x[s, s].reshape(36, -1) for x in p[-2:]]
    integrals = np.r_[p[-3][s, s].ravel(), (B @ R.T).ravel(), 0.0]
    E = np.empty(2)
    C = np.empty((2, 400))
    basis.call("roots", 2, basis.spin(), integrals, E, C)
    _, _, keys, signs = spin_strings(6, 3)
    lookup = {int(k): i for i, k in enumerate(ci.key)}
    roots = np.empty_like(C)
    roots[:, [lookup[int(k)] for k in keys]] = C * signs
    res = np.array([np.linalg.norm(ci.sigma(v) - e * v) for e, v in zip(E, roots)])
    if max(res) > 1e-9:
        raise RuntimeError("CASCI root residual", res)
    return E, roots, np.r_[res, 0.0, 0.0, 0.0]
