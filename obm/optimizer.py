import time
from pathlib import Path

import numpy as np

from .parameters import settings
from . import gxtb as gx
from .basis import arr
from .model import run
from .mr import D, I, V, lib, ptr

step = lib.obm_step
step.argtypes = [I, I, I, D, D] + [V] * 6


def mrstep(z, x, previous=None):
    if gx.lib.gx_pairing() or gx.lib.gx_srobm():
        return run(z, x, fast=True)
    return run(z, x, fast=True, tol=1e-10, cap=44, previous=previous)


def minimize(z, x, method, base, seam=True, maxiter=160, previous=None):
    base = Path(base)
    base.parent.mkdir(exist_ok=True, parents=True)
    n = x.size
    s = np.zeros(n)
    last = s.copy()
    B = np.eye(n) * 2
    trust = 0.20
    score = np.zeros(4)
    b = previous
    start = time.time()
    old = None
    mode = -1
    hist = 0
    bad = 0
    best = np.inf
    stage = 0
    phase_count = 0
    sigmas = (4.0, 12.0, 30.0)
    with base.with_suffix(".log").open("w") as f:
        for it in range(maxiter):
            try:
                gx.lib.gx_guess(0, V())
                gx.lib.gx_geometry_mode(
                    int(
                        not (
                            gx.lib.gx_pairing()
                            or gx.lib.gx_srobm()
                            or gx.lib.gx_ci_solver() == 2
                        )
                    )
                )
                try:
                    try:
                        a = method(z, x, previous=b)
                    except RuntimeError as err:
                        if str(err) != "gx_run status 1":
                            raise
                        ref = gx.run(z, x, temp=settings().etemp_retry, gradient=False)
                        den = arr((ref["C"] * ref["occ"]) @ ref["C"].T)
                        gx.lib.gx_guess(len(den), V(den.ctypes.data))
                        print(it, "anneal", file=f, flush=True)
                        a = method(z, x, previous=b)
                finally:
                    gx.lib.gx_geometry_mode(0)
                    gx.lib.gx_guess(0, V())
                gap = a.E[1] - a.E[0]
                alpha = 0.02
                sigma = sigmas[stage]
                merit = a.E.mean() + sigma * gap**2 / (gap + alpha) if seam else a.E[0]
                if old is not None:
                    if mode == 1 and gap > max(0.0008, old[1] * 1.45) and gap > 0.0003:
                        raise ArithmeticError("gap backtrack")
                    if mode != 1 and merit > old[0] + 1e-8:
                        raise ArithmeticError("merit backtrack")
            except (ValueError, RuntimeError, ArithmeticError) as err:
                print(it, "reject", str(err).replace("\n", " "), file=f, flush=True)
                if old is None:
                    return "failed"
                if bad >= 6:
                    if mode != 2 or stage >= 2:
                        return "stalled"
                    stage += 1
                    phase_count = 0
                    hist = 0
                    B = np.eye(n) / sigmas[stage]
                    trust = 0.04
                    old = (
                        b.E.mean() + sigmas[stage] * old[1] ** 2 / (old[1] + 0.02),
                        old[1],
                    )
                    s = -(b.grad[1] - b.grad[0]).ravel()
                    s *= 0.005 / max(np.linalg.norm(s), 1e-12)
                    bad = 0
                    x = b.xyz + s.reshape(-1, 3)
                    continue
                bad += 1
                trust = max(0.002, trust * 0.65)
                s *= 0.4
                x = b.xyz + s.reshape(-1, 3)
                continue
            phase = 0 if not seam else (1 if mode == 1 or gap < 0.002 else 2)
            if phase != mode:
                hist = 0
                B = np.eye(n) * (2 if phase != 2 else 1 / sigma)
                mode = phase
                if phase == 1:
                    trust = 0.05
            if (
                phase == 2
                and stage < 2
                and (phase_count >= 16 or (phase_count > 3 and score[0] < 0.001))
            ):
                stage += 1
                sigma = sigmas[stage]
                phase_count = 0
                hist = 0
                B = np.eye(n) / sigma
                trust = 0.07
                merit = a.E.mean() + sigma * gap**2 / (gap + alpha)
            phase_count += 1
            grad = (
                a.grad
                if phase != 2
                else arr(
                    a.grad.mean(axis=0)
                    + sigma
                    * gap
                    * (gap + 2 * alpha)
                    / (gap + alpha) ** 2
                    * (a.grad[1] - a.grad[0])
                )
            )
            rc = step(
                n, phase == 1, hist, gap, trust, *ptr(grad, a.h, B, last, s, score)
            )
            if rc:
                return "rank" + str(rc)
            ok = (not seam or gap <= 5e-5) and score[0] <= (3e-4 if seam else 1e-4)
            print(
                it,
                phase,
                sigma,
                *a.E,
                gap,
                *score,
                *a.ids,
                int(ok),
                time.time() - start,
                file=f,
                flush=True,
            )
            value = gap + score[0] if seam else a.E[0]
            data = dict(
                z=z,
                x=x,
                E=a.E,
                grad=a.grad,
                h=a.h,
                ids=a.ids,
                score=score,
                ok=ok,
                it=it,
                phase=phase,
                den=arr((a.reference["C"] * a.reference["occ"]) @ a.reference["C"].T),
                eref=a.reference["energy"],
            )
            if value < best:
                np.savez(str(base) + "_best", **data)
                best = value
            np.savez(base, **data)
            if ok:
                return "ok"
            if not bad:
                trust = min(0.28 if phase != 1 else 0.05, trust * 1.18)
            hist = 1
            bad = 0
            old = (merit, gap)
            b = a
            x = x + s.reshape(-1, 3)
    return "budget"
