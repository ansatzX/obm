"""Singlet, shell, kernel, gauge and response checks for sr-OBM."""

import numpy as np
from scipy.special import erf
import obm
from obm import model, mr
from obm.parameters import parameters
from representatives import benzene, geometry
from shells import check, close


def params(mode, solver="auto"):
    return {"obm": dict(active_selector=mode, two_body="srobm", ci_solver=solver)}


def main():
    model.gx.tight()
    z, x = geometry("formaldehyde_0")
    for key in ("ci_solver", "two_body"):
        with np.testing.assert_raises(ValueError):
            with parameters({"obm": {key: "unknown"}}):
                pass
    with parameters({"exchange": dict(frscale=0.23, lrscale=0.74, omega=0.37)}):
        r = np.array([1.0, 2.0, 10.0])
        w = np.empty_like(r)
        d = w.copy()
        model.gx.lib.gx_sr_kernel(len(r), *mr.ptr(r, w, d))
        t = 0.37 * r
        close(w, 0.23 + 0.74 * erf(t), 1e-14)
        close(d, w - 2 * 0.74 * t * np.exp(-t * t) / np.sqrt(np.pi), 1e-14)
    with np.testing.assert_raises(NotImplementedError):
        obm.hessian(z, x, param=params("canonical"))
    for mode in ("canonical", "mokit"):
        check(mode, z, x, 0, params)
        check(mode, z, x, 1, params)
        check(mode, *benzene(), 0, params)
        y = x.copy()
        y[:, 2] = 0
        y[1, 0] = 1.30162482 / 0.529177210903
        a = obm.single_point(z, y, param=params(mode))
        gap = np.diff(a.energy)[0] * 27.211386245988
        close(gap, 3.29975061 if mode == "canonical" else 3.31668219, 1.0e-7)
        print(mode, "planar", gap)


if __name__ == "__main__":
    main()
