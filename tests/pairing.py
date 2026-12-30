"""Pairing selection, adjoints and cold optimization replay."""

from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import obm
from fastdiff import geometry
from obm._pairing import eig
from obm.model import gx, run
from obm.parameters import parameters

z, x = geometry("formaldehyde_0")
p = {"obm": {"active_selector": "mokit"}}
for value in ["MOKIT", "", 1, "canonical\n"]:
    with np.testing.assert_raises(ValueError):
        with parameters({"obm": {"active_selector": value}}):
            pass
with np.testing.assert_raises(NotImplementedError):
    obm.hessian(z, x, param=p)
for rev in [False, True]:
    with np.testing.assert_raises_regex(ValueError, "degenerate"):
        eig(np.eye(4), 1, rev)
    u, pull = eig(np.diag([0.0, 0.0, 1.0, 1.0]), 2, rev)
    assert np.isfinite(pull(np.ones_like(u))).all()
gx.tight()
for rank, method in enumerate(["CASCI", "MRCI"]):
    default = obm.single_point(z, x, method)
    explicit = obm.single_point(
        z, x, method, param={"obm": {"active_selector": "canonical"}}
    )
    for a, b in zip(vars(default).values(), vars(explicit).values()):
        assert a.tobytes() == b.tobytes()
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "pair.toml"
        path.write_text('[obm]\nactive_selector = "mokit"\n')
        status, y = obm.optimize(z, x, method, param=path, output=tmp, maxiter=3)
        point = obm.single_point(z, y, method, param=p)
        with np.load(Path(tmp) / "trajectory.npz") as d:
            assert d["it"] > 0
            assert d["E"].tobytes() == point.energy.tobytes()
            assert d["grad"].tobytes() == point.gradient.tobytes()
    with parameters(p):

        def calc(y, grad=False):
            return run(z, y, rank=rank, fast=bool(rank), grad=grad, tol=3e-13)

        b = calc(x, True)
        assert np.linalg.norm(b.U.T @ b.U - np.eye(b.n)) < 1e-12
        v = np.random.default_rng(4).normal(size=x.shape)
        v /= np.linalg.norm(v)
        step = 1e-4
        fd = sum(
            w * calc(x + step * t * v).E
            for w, t in ((1, -2), (-8, -1), (8, 1), (-1, 2))
        ) / (12 * step)
        assert max(abs(fd - b.grad.reshape(2, -1) @ v.ravel())) < 1e-8
        assert np.linalg.norm(b.etf.sum(0)) < 1e-10

# The combined and split transition responses must agree, including both
# overlap conventions, on a regular geometry.
from unittest.mock import patch

for method in ["CASCI", "MRCI"]:
    base = obm.single_point(z, x, method, param=p)
    with patch.object(gx.lib, "gx_response", return_value=5):
        combined = obm.single_point(z, x, method, param=p)
    for key in ("gradient", "h", "nac_etf", "nac_exact"):
        np.testing.assert_allclose(
            getattr(combined, key), getattr(base, key), atol=1e-9, rtol=0
        )

# A canonical degeneracy spanning the old discrete cut must not rotate
# the selected physical projector. Test both sides simultaneously.
from obm._pairing import Pairing
from obm._response import Fermi
from obm.parameters import settings

with parameters(p):
    data = run(z, x, rank=0, grad=False).p
    e = data[5].copy()
    o = round(sum(data[6]) / 2)
    e[o - 4] = e[o - 3]
    e[o + 3] = e[o + 2]
    tau = settings().etemp * 3.166808578545117e-6
    mu = Fermi(e, o, tau).mu
    occ = 2 / (1 + np.exp((e - mu) / tau))

    def evaluate(rot):
        v = [a.copy() for a in data]
        v[4:7] = [v[4] @ rot, e, occ]
        selector = Pairing(v, o - 3)
        active = (selector.X @ selector.U)[:, o - 3 : o + 3]
        return active @ active.T

    identity = np.eye(len(e))
    rot = identity.copy()
    for j in (o - 4, o + 2):
        rot[j : j + 2, j : j + 2] = [[0.6, -0.8], [0.8, 0.6]]
    np.testing.assert_allclose(evaluate(identity), evaluate(rot), atol=1e-12, rtol=0)
