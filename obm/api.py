from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import RLock

import numpy as np

from .parameters import settings, parameters
from . import casci, model as mrci, optimizer
from .basis import val
from .mr import V

_lock = RLock()


@dataclass(frozen=True)
class Result:
    """Two singlet roots. Energies in Ha, gradients, g and h in Ha/bohr, NACs in inverse bohr."""

    energy: np.ndarray
    gradient: np.ndarray
    g: np.ndarray
    h: np.ndarray
    nac_etf: np.ndarray
    nac_exact: np.ndarray
    active: np.ndarray


def _inputs(z, x, method, model):
    if not isinstance(model, str) or model != "OBM1":
        raise ValueError(f"Unknown OBM model {model!r}. Supported model: OBM1")
    z = np.asarray(z)
    x = np.ascontiguousarray(x, float)
    if (
        z.ndim != 1
        or z.dtype.kind not in "iu"
        or not len(z)
        or np.any(z < 1)
        or np.any(z > 103)
    ):
        raise ValueError("Expected integer atomic numbers 1 to 103")
    if x.shape != (len(z), 3) or not np.isfinite(x).all():
        raise ValueError("Expected finite (n,3) coordinates in bohr")
    if method not in ("CASCI", "MRCI"):
        raise ValueError("Expected CASCI or MRCI")
    z = z.astype(np.int32)
    ne = sum(val(i) for i in z)
    if ne % 2 or ne < 6:
        raise ValueError("Requires a closed shell and at least three occupied orbitals")
    dims = np.empty(3, np.int32)
    if (
        casci.gx.lib.gx_size(len(z), z.ctypes.data, dims.ctypes.data)
        or dims[1] < ne // 2 + 3
    ):
        raise ValueError("Requires at least three virtual orbitals")
    return z, x


def single_point(z, x, method="CASCI", *, model="OBM1", param=None):
    """Compute energies, analytic derivatives and couplings using a fresh SCF guess."""
    gx = casci.gx

    def compute():
        return casci.solve(z, x) if method == "CASCI" else mrci.run(z, x, fast=True)

    with _lock, parameters(param):
        z, x = _inputs(z, x, method, model)
        gx.lib.gx_geometry_mode(0)
        gx.lib.gx_guess(0, V())
        try:
            try:
                b = compute()
            except RuntimeError as err:
                if str(err) != "gx_run status 1":
                    raise
                ref = gx.run(z, x, temp=settings().etemp_retry, gradient=False)
                den = casci.arr((ref["C"] * ref["occ"]) @ ref["C"].T)
                gx.lib.gx_guess(len(den), V(den.ctypes.data))
                b = compute()
        finally:
            gx.lib.gx_guess(0, V())
        etf, exact = (
            (b.d_nac_etf, b.d_nac_exact) if method == "CASCI" else (b.etf, b.exact)
        )
        return Result(b.E, b.grad, b.grad[1] - b.grad[0], b.h, etf, exact, b.ids)


def optimize(
    z, x, method="CASCI", *, model="OBM1", param=None, target="seam", maxiter=230, output=None
):
    """Optimize a seam or S0. Return status and last accepted geometry. Optionally retain logs under output."""
    if target not in ("seam", "s0") or not isinstance(maxiter, int) or maxiter < 1:
        raise ValueError("Expected target seam or s0 and positive maxiter")
    with _lock, parameters(param), TemporaryDirectory() as tmp:
        z, x = _inputs(z, x, method, model)
        base = Path(tmp if output is None else output) / "trajectory"
        if output is not None and any(base.parent.glob("trajectory*")):
            raise FileExistsError(base)
        status = optimizer.minimize(
            z,
            x,
            casci.solve if method == "CASCI" else optimizer.mrstep,
            base,
            target == "seam",
            maxiter,
        )
        if not base.with_suffix(".npz").exists():
            return status, None
        with np.load(base.with_suffix(".npz")) as d:
            return status, d["x"]


def hessian(z, x, method="CASCI", *, model="OBM1", param=None, roots=(0, 1)):
    """Return ordered analytic nuclear Hessians [root,3*n,3*n] in Ha/bohr²."""
    from ._hessian import solve

    keys = tuple(roots)
    if (
        not keys
        or any(
            isinstance(k, (bool, np.bool_))
            or not isinstance(k, (int, np.integer))
            or k not in (0, 1)
            for k in keys
        )
        or len(set(keys)) != len(keys)
    ):
        raise ValueError("Expected distinct roots from (0, 1)")
    gx = casci.gx
    with _lock, parameters(param):
        z, x = _inputs(z, x, method, model)
        if gx.lib.gx_srobm():
            raise NotImplementedError("srobm supports first derivatives only")
        if gx.lib.gx_pairing():
            raise NotImplementedError("mokit supports first derivatives only")
        old = gx.lib.gx_is_tight()
        gx.tight()
        gx.lib.gx_guess(0, None)
        try:
            return solve(z, x, method == "MRCI", keys)
        finally:
            gx.lib.gx_guess(0, None)
            gx.tight(old)
