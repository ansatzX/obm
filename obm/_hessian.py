"""Analytic ordered second variations, including singlet CI response."""

import numpy as np

from . import gxtb as gx
from . import model, mr
from ._fold import Fold
from ._response import Reference
from .basis import P, atomic
from .mr import I, V, ptr
from .parameters import settings

density = mr.fn("density", [V] * 4)
cp = mr.fn("cp", [V, I, V, V, I, V, V, V])


class Operator(mr.CI):
    def __init__(self, c, f, B, W):
        self.data = [np.ascontiguousarray(v, float) for v in (f, B, W)]
        n = len(f)
        info = np.zeros(3, np.int32)
        self.ctx = mr.fast(
            mr.plan,
            n,
            c,
            B.shape[-1],
            *ptr(*self.data, None, None, None),
            0,
            None,
            info.ctypes.data,
        )
        if not self.ctx:
            raise ArithmeticError(("singlet operator", info))
        self.d = int(info[1])


def eigen(h, rank):
    if not rank:
        vals, vec = np.linalg.eigh(np.stack([h.sigma(u) for u in np.eye(h.d)], axis=1))
        if np.min(np.diff(vals[:3])) < 1e-10:
            raise ValueError("Degenerate CI roots")
        return vals, vec.T.copy()
    e = np.zeros(2)
    roots = np.zeros((2, h.d))
    stat = np.zeros(5)
    rc = model.solveci(h.ctx, 72, 300, 4e-14, *ptr(e, roots, stat), 0)
    # Near machine precision, accumulated projected products can stagnate.
    # Re-evaluate sigma from both Ritz vectors in a fresh, smaller subspace.
    if rc == 5:
        rc = model.solveci(h.ctx, 32, 160, 4e-14, *ptr(e, roots, stat), 1)
    if rc:
        raise ArithmeticError(("Davidson", rc, stat))
    return e, roots


def coupling(h, rank, e, roots, k, rhs):
    if rank:
        v = np.empty_like(rhs)
        res = np.empty(len(rhs))
        rc = cp(h.ctx, k, *ptr(e, roots), len(rhs), *ptr(rhs, v, res))
        if rc:
            raise ArithmeticError(("CP-CI", rc))
    else:
        selection = np.arange(len(e)) != k
        q = roots[selection]
        v = ((rhs @ q.T) / (e[selection] - e[k])) @ q
    # Both terms of the stationary CI second variation, with no second
    # derivative of the CI vector and no projection of the final Hessian.
    return -np.einsum("ik,jk->ij", rhs, v) - np.einsum("ik,jk->ij", v, rhs)


def solve(z, x, rank, keys, *, raw=False):
    try:
        ref = gx.run(z, x, gradient=False)
    except RuntimeError as exc:
        if str(exc) != "gx_run status 1":
            raise
        hot = gx.run(z, x, temp=settings().etemp_retry, gradient=False)
        den = np.ascontiguousarray((hot["C"] * hot["occ"]) @ hot["C"].T)
        gx.lib.gx_guess(len(den), den.ctypes.data)
        try:
            ref = gx.run(z, x, gradient=False)
        finally:
            gx.lib.gx_guess(0, None)
    from ._pairing import canonical

    if canonical(ref["eps"], round(sum(ref["occ"])) // 2, rank) != (3, 3):
        raise NotImplementedError("expanded CASCI supports first derivatives only")
    f = np.searchsorted(
        np.repeat(ref["shell_atom"], 2 * ref["shell_l"] + 1), np.arange(len(z) + 1)
    )
    scf = Reference(z, x, ref)
    fold = Fold(
        scf,
        rank,
        f,
        np.array([P[j]["gam"] for j in z]),
        ref["S"],
        np.concatenate([atomic(j) for j in z]),
    )
    core = fold.c if rank else 0
    _, F, B, G = fold.evaluate()
    n = len(F.v)
    W = fold.weight(B.v, G.v)
    op = Operator(core, F.v, B.v, W)
    e, roots = eigen(op, rank)
    size = x.size
    tangents = []
    rhs = np.empty((len(keys), size, op.d))
    for i, dx in enumerate(np.eye(size).reshape(size, -1, 3)):
        a = scf.solve(dx)
        _, u, b, g = fold.evaluate(a)
        a.g = g.a
        a.b = b.a
        a.w = fold.weight(b.a, G.v) + fold.weight(B.v, g.a, False)
        # d(B W^T) = [dB,B] [W,dW]^T
        deriv = Operator(core, u.a, np.hstack((b.a, B.v)), np.hstack((W, a.w)))
        for j, k in enumerate(keys):
            rhs[j, i] = -deriv.sigma(roots[k])
        tangents.append(a)
    out = np.empty((len(keys), size, size))
    weights = []
    for j, k in enumerate(keys):
        dm = np.empty((n, n))
        gamma = np.empty((n * n, n * n))
        if density(op.ctx, *ptr(roots[k], dm, gamma)):
            raise ArithmeticError("CI density")
        if abs(np.sum(dm * F.v) + np.sum((gamma @ B.v) * W) - e[k]) > 1e-9:
            raise ArithmeticError("CI contraction mismatch")
        # Only pair-exchange symmetric variations of the ERI occur.
        two = gamma + gamma.T
        left = two @ W
        right = two @ B.v
        weights.append((dm, left, right))
        out[j] = coupling(op, rank, e, roots, k, rhs[j])
        # Expand both differentiated pair factors before contraction.
        # Keep the original ordered density for the two product terms.
        contracted = [gamma @ a.b for a in tangents]
        metric_fixed = [fold.weight(a.b, G.v) for a in tangents]
        for i, a in enumerate(tangents):
            for l, b in enumerate(tangents):
                cross = np.sum(contracted[i] * metric_fixed[l]) + np.sum(
                    contracted[l] * metric_fixed[i]
                )
                mixed = fold.weight(a.b, b.g, False) + fold.weight(b.b, a.g, False)
                out[j, i, l] += cross + np.sum(right * mixed)
        del contracted, metric_fixed
    for i, a in enumerate(tangents):
        for l, b in enumerate(tangents):
            if not raw and l < i:
                out[:, i, l] = out[:, l, i]
                continue
            h = scf.solve(a, b)
            off, u, p, g = fold.evaluate(a, b, h)
            metric = fold.weight(B.v, g.h, False)
            for j, (dm, left, right) in enumerate(weights):
                out[j, i, l] += (
                    h.energy
                    + off.h
                    + np.sum(dm * u.h)
                    + np.sum(left * p.h)
                    + 0.5 * np.sum(right * metric)
                )
    if not np.isfinite(out).all():
        raise ArithmeticError("Non-finite Hessian")
    return out
