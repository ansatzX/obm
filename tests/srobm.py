"""Range-separated default OBM1 kernel, overrides, gauge and analytic Hessians."""

import numpy as np
from scipy.special import erf
import obm
from obm import model, mr
from obm.parameters import parameters
from representatives import benzene, geometry
from shells import check, close


def params(mode, solver="auto"):
    return {"obm": dict(active_selector=mode, two_body="srobm", ci_solver=solver)}


def check_hessian(z, x, method, param):
    H = obm.hessian(z, x, method, param=param)
    skew = np.linalg.norm(H - H.transpose(0, 2, 1), ord=np.inf, axis=(1, 2))
    assert max(skew) < 1.0e-12
    for i in (0, 5, 11):
        d = np.zeros_like(x)
        d.ravel()[i] = 1.0
        h = 5.0e-5
        g = lambda t: obm.single_point(z, x + t * d, method, param=param).gradient.reshape(2, -1)
        fd = (g(-2 * h) - 8 * g(-h) + 8 * g(h) - g(2 * h)) / (12 * h)
        close(fd, H[:, :, i], 1.0e-7)


def main():
    model.gx.tight()
    z, x = geometry("formaldehyde_0")
    for method in ("CASCI", "MRCI"):
        default = obm.single_point(z, x, method)
        explicit = obm.single_point(z, x, method, param=params("canonical"))
        legacy = obm.single_point(z, x, method, param={"obm": {"two_body": "full"}})
        for a, b in zip(vars(default).values(), vars(explicit).values()):
            assert a.tobytes() == b.tobytes()
        assert np.max(np.abs(default.energy - legacy.energy)) > 1.0e-3
    for key in ("ci_solver", "two_body"):
        with np.testing.assert_raises(ValueError):
            with parameters({"obm": {key: "unknown"}}):
                pass
    custom_ex = {"exchange": dict(frscale=0.23, lrscale=0.74, omega=0.37)}
    with parameters(custom_ex):
        r = np.array([1.0, 2.0, 10.0])
        w = np.empty_like(r)
        d = w.copy()
        model.gx.lib.gx_sr_kernel(len(r), *mr.ptr(r, w, d))
        t = 0.37 * r
        close(w, 0.23 + 0.74 * erf(t), 1e-14)
        close(d, w - 2 * 0.74 * t * np.exp(-t * t) / np.sqrt(np.pi), 1e-14)
    for method in ("CASCI", "MRCI"):
        check_hessian(z, x, method, None)
        check_hessian(z, x, method, custom_ex)
        check_hessian(z, x, method, {"obm": {"two_body": "full"}})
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
