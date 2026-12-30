"""Spin-pure dense singlets and complete active shells."""

import numpy as np
import obm
from obm import _dense, _pairing, model, basis
from obm.parameters import parameters
from representatives import benzene, geometry


def close(x, y, limit=1e-9):
    err = np.max(np.abs(x - y))
    assert err < limit, (err, limit)
    return float(err)


def params(mode, solver="auto"):
    return {"obm": dict(active_selector=mode, ci_solver=solver)}


def compare(a, b, rot=np.eye(3), idx=slice(None)):
    phase = 1 if (a.exact[idx] @ rot * b.exact).sum() > 0 else -1
    return [
        close(a.E, b.E),
        close(a.grad[:, idx] @ rot, b.grad),
        close(a.g[idx] @ rot, b.g),
        *[
            close(x[idx] @ rot, y * phase, 1e-8)
            for x, y in zip((a.h, a.etf, a.exact), (b.h, b.etf, b.exact))
        ],
    ]


def densities(b):
    # Native uncontracted active-space 1- and 2-RDMs in alpha-major order.
    _, _, keys, signs = _dense.spin_strings(6, 3)
    w = b.roots[:, [list(b.keys).index(i) for i in keys]] * signs
    w = np.ascontiguousarray(w)
    data = np.empty((3, 1333))
    for d, (i, j) in zip(data, [(0, 0), (1, 1), (0, 1)]):
        basis.call("dm", w[i], w[j], d)
    return data


def check(mode, z, x, rank, params=params):
    with parameters(params(mode)):

        def point(z, x, ref=None):
            return model.run(z, x, rank=rank, fast=bool(rank), tol=3e-13, reference=ref)

        a = point(z, x)
        rng = np.random.default_rng(457)
        rot = np.linalg.qr(rng.normal(size=(3, 3)))[0]
        idx = rng.permutation(len(z))
        print(
            mode,
            rank,
            len(z),
            "rigid+permutation",
            compare(a, point(z[idx], x[idx] @ rot + [1.0, 2.0, 3.0]), rot, idx),
        )
        if rank:
            c = model.run(z, x, rank=1, fast=False, tol=3e-13)
            print(mode, "fast vs determinant", compare(a, c))
            return
        if len(z) == 12:
            assert a.ko == 4 and len(a.ids) == 7 and a.dim == 490
            for _ in range(3):
                ref = a.reference.copy()
                C = ref["C"] = ref["C"].copy()
                for i in np.split(
                    np.arange(a.n), np.where(np.diff(ref["eps"]) > 1e-10)[0] + 1
                ):
                    if len(i) > 1:
                        C[:, i] = (
                            C[:, i] @ np.linalg.qr(rng.normal(size=(len(i), len(i))))[0]
                        )
                b = point(z, x, ref)
                print(
                    mode,
                    "gauge",
                    close(a.active @ a.active.T, b.active @ b.active.T, 1e-10),
                    compare(a, b),
                )
            with np.testing.assert_raises_regex(ValueError, "4[+]3"):
                model.run(z, x, rank=1, fast=True)
    with parameters(params(mode, "davidson")):
        b = point(z, x)
    print(mode, len(z), "davidson", compare(a, b))
    if len(a.ids) == 6:
        b.roots *= np.sign((a.roots * b.roots).sum(1))[:, None]
        d = densities(a) - densities(b)
        print("1- and 2-RDM", close(d[:, :36], 0.0), close(d[:, 36:-1], 0.0))


def main():
    model.gx.tight()
    z, x = geometry("formaldehyde_0")
    with np.testing.assert_raises(ValueError):
        with parameters({"obm": {"ci_solver": "unknown"}}):
            pass
    with np.testing.assert_raises(NotImplementedError):
        obm.hessian(*benzene())
    for mode in ("canonical", "mokit"):
        check(mode, z, x, 0)
        check(mode, *benzene(), 0)
    with np.testing.assert_raises_regex(ValueError, "eight"):
        _pairing.sizes(5, 4, 0)
    assert _pairing.shell([6.0, 5.0, 4.0, 4.0, 4.0, 2.0]) == 5
    a = model.run(z, x, rank=0, grad=False)
    op = _dense.Expanded(a.c - 1, 4, 4, a.p)
    assert op.cs == 1764
    close(op.solve()[0], op.solve(True)[0])


if __name__ == "__main__":
    main()
