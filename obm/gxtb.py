# SPDX-License-Identifier: LGPL-3.0-or-later
from .parameters import settings
from ._native import LIB_DIR
import ctypes as ct

import numpy as np

lib = ct.CDLL(str(LIB_DIR / "libgxtb.so"))
I, V, D = ct.c_int32, ct.c_void_p, ct.c_double
lib.gx_size.argtypes = [I, V, V]
lib.gx_run.argtypes = [I, V, V, D, D, I] + [V] * 18
lib.gx_guess.argtypes = [I, V]
lib.gx_guess.restype = None
lib.gx_geometry_mode.argtypes = [I]
lib.gx_geometry_mode.restype = None


def run(z, x, charge=0.0, temp=None, gradient=True, basis_only=False):
    """Cartesian bohr input. Row-major atomic unit outputs. Restricted reference."""
    z = np.asarray(z)
    if z.ndim != 1 or z.dtype.kind not in "iu" or not np.all((z >= 1) & (z <= 103)):
        raise ValueError("atomic numbers")
    z = np.ascontiguousarray(z, dtype=np.int32)
    x = np.ascontiguousarray(x, dtype=np.float64)
    n = len(z)
    if x.shape != (n, 3):
        raise ValueError("x must be (n,3)")
    dims = np.empty(3, np.int32)
    if lib.gx_size(n, z.ctypes.data, dims.ctypes.data):
        raise ValueError("dimensions")
    s, m, p = map(int, dims)
    a = {
        k: np.empty(s, np.int32)
        for k in ("shell_atom", "shell_l", "shell_nprim", "shell_prim_offset")
    }
    for k, shape in dict(
        prim_exp=p,
        prim_coeff=p,
        q=n,
        cn=n,
        S=(m, m),
        D=(3, m, m),
        Q=(6, m, m),
        H=(m, m),
    ).items():
        a[k] = np.empty(shape)
    if not basis_only:
        for k, shape in dict(energy=1, C=(m, m), eps=m, occ=m, terms=16).items():
            a[k] = np.empty(shape)
        if gradient:
            a["grad"] = np.empty((n, 3))
    ptr = [v.ctypes.data for v in a.values()]
    rc = lib.gx_run(
        n,
        z.ctypes.data,
        x.ctypes.data,
        charge,
        settings().etemp if temp is None else temp,
        basis_only,
        *ptr,
        *([None] * (18 - len(ptr))),
    )
    if rc:
        raise RuntimeError(f"gx_run status {rc}")
    if not basis_only:
        a["energy"] = float(a["energy"][0])
    return a


lib.gx_pullback.argtypes = [I, V, V, D, D] + [V] * 9 + [D] + [V] * 7
lib.gx_pullback_block.argtypes = lib.gx_pullback.argtypes + [V]


def pullback(
    z,
    x,
    a,
    bar_Eref=0.0,
    bar_S=None,
    bar_C=None,
    bar_eps=None,
    bar_occ=None,
    gamma=None,
    charge=0.0,
    temp=None,
    spectral=None,
):
    """a is the unmodified run() result for this geometry and temperature. gamma uses full MO indices."""
    z = np.ascontiguousarray(z, np.int32)
    x = np.ascontiguousarray(x, float)
    if x.shape != (len(z), 3):
        raise ValueError("geometry")
    dims = np.empty(3, np.int32)
    if lib.gx_size(len(z), z.ctypes.data, dims.ctypes.data):
        raise ValueError("elements")
    m = int(dims[1])
    mm = (m, m)
    n = len(z)
    grad = np.empty_like(x)
    stats = np.empty(4)
    keep = []

    def ptr(y, shape):
        if y is None:
            return None
        y = np.ascontiguousarray(y, float)
        if y.shape != shape:
            raise ValueError((y.shape, shape))
        keep.append(y)
        return y.ctypes.data

    args = [
        ptr(a[k], s)
        for k, s in zip(
            "S D Q H q cn C eps occ".split(),
            [mm, (3, m, m), (6, m, m), mm, (n,), (n,), mm, (m,), (m,)],
        )
    ]
    bars = [
        ptr(y, s)
        for y, s in zip(
            [bar_S, bar_C, bar_eps, bar_occ, gamma], [mm, mm, (m,), (m,), mm]
        )
    ]
    rc = lib.gx_pullback_block(
        n,
        z.ctypes.data,
        x.ctypes.data,
        charge,
        settings().etemp if temp is None else temp,
        *args,
        bar_Eref,
        *bars,
        ptr(spectral, mm),
        grad.ctypes.data,
        stats.ctypes.data,
    )
    if rc:
        raise RuntimeError((rc, stats))
    return grad, stats


def tight(enable=True):
    lib.gx_tight(I(int(enable)))


lib.gx_window.argtypes = [I, I, I, V, V, V, D, V, V]


def window(e, o, ids, cross=None, threshold=1e-5):
    e = np.ascontiguousarray(e, float)
    ids = np.array(ids, np.int32, order="C", copy=True)
    if e.ndim != 1 or ids.ndim != 1:
        raise ValueError("window dimensions")
    if cross is not None:
        cross = np.ascontiguousarray(cross, float)
        if cross.shape != (len(ids), len(e)):
            raise ValueError("cross dimensions")
    gaps = np.empty(2)
    flag = I()
    if lib.gx_window(
        len(e),
        o,
        len(ids),
        e.ctypes.data,
        None if cross is None else cross.ctypes.data,
        ids.ctypes.data,
        threshold,
        gaps.ctypes.data,
        ct.byref(flag),
    ):
        raise ValueError("invalid active space")
    return ids, *gaps, bool(flag.value)
