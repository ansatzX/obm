"""Cross-check the C defaults, runtime overrides and relaxed derivatives."""
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Barrier
import tomllib

import numpy as np

import obm
from fastdiff import check, geometry
from obm.parameters import lib, parameters, settings

full = Path("params/obm1.toml")
custom = Path("tests/perturbed.toml")
z, x = geometry("formaldehyde_0")
data = tomllib.loads(custom.read_text())


def compare(a, b):
    for name in vars(a):
        err = np.max(np.abs(getattr(a, name) - getattr(b, name)))
        assert err < 1e-15, (name, err)


def invalid(p, msg):
    with np.testing.assert_raises_regex(ValueError, msg):
        with parameters(p):
            pass


for name in ["OBM_PARAM_FILE", "OBM_PARAM_PATH"]:
    os.environ.pop(name, None)
with parameters(full):
    assert lib.obm_param_is_default()
with parameters(tomllib.loads(full.read_text())):
    assert lib.obm_param_is_default()
for rank, method in enumerate(["CASCI", "MRCI"]):
    def point(param=None):
        return obm.single_point(z, x, method, param=param)

    default = point({})
    compare(default, point(full))
    tuned = point(custom)
    compare(tuned, point(data))
    compare(default, point())
    de = np.max(abs(default.energy - tuned.energy))
    dg = np.max(abs(default.gradient - tuned.gradient))
    print(method, "max changes", de, dg)
    assert de > 1e-5 and dg > 1e-5
    for change in [{"obm": {"two_body": "full"}}, {"element": {"C": {"obm_s1c_scale": 0.99}}},
                   {"obm": {"gamma_scale": 1.01}}, {"obm": {"etemp": 5000}}]:
        assert np.max(abs(point(change).energy - default.energy)) > 1e-10, change
    assert (
        np.max(
            abs(
                point({"obm": {"two_body": "full", "ax": 0.5}}).energy
                - point({"obm": {"two_body": "full"}}).energy
            )
        )
        > 1e-10
    )
    with parameters(custom):
        assert not lib.obm_param_is_default()
        assert settings(6).one_center == 0.423 * 1.008
        assert settings(8).two_center == 0.535 * 0.993
        assert settings().etemp_retry == 8300
        check("formaldehyde_0", rank, cartesian=True)
    for param in [str(custom), data]:
        status, y = obm.optimize(z, x, method, maxiter=1, param=param)
        assert status in ("ok", "budget") and np.isfinite(y).all()
    compare(default, point())

with TemporaryDirectory() as tmp:
    path = Path(tmp) / "obm1.toml"
    path.write_text("[obm]\nax = 0.4\n")
    os.environ["OBM_PARAM_PATH"] = f"{tmp}/missing:{tmp}"
    with parameters(None):
        assert settings().ax == 0.4
    os.environ["OBM_PARAM_FILE"] = str(custom)
    compare(tuned, point())
    compare(default, point(full))
    os.environ["OBM_PARAM_FILE"] = str(path) + ".missing"
    invalid(None, "missing")
    compare(default, point({}))
    del os.environ["OBM_PARAM_FILE"], os.environ["OBM_PARAM_PATH"]
    for text, msg in [
        ("[missing]", "unknown section"), ("[element.Xx]", "unknown section"),
        ("[obm]\naxx=1", "unknown key"), ("[obm]\nax=0\nax=1", "duplicate"),
        ("[obm]\n[obm]", "duplicate"), ("[meta]\nversion=2", "metadata"),
        ("[obm]\nax=0.5junk", "invalid"), ("[obm]\nax=1e999", "invalid"),
        ("[obm]\nax=inf", "invalid"), ("[obm]\nax=nan", "invalid"),
        ("[element.O.shells.2p]\nexp=[1,2]", "dimensions"),
        ("[element.O]\nns=3", "fixed"), ("[exchange]\noffdiag=1", "dimensions"),
        ("[exchange]\nkq=[0,0,0,0,0]", "dimensions"),
    ]:
        path.write_text(text)
        invalid(path, msg)

for key in ("etemp", "etemp_retry", "gamma_scale", "s1c_scale"):
    invalid({"obm": {key: 0}}, key)
invalid({"obm": {"ax": True}}, "numeric")
invalid({"element": {"C": {"gam": float("nan")}}}, "gam")
invalid({"obm": {"bad": 1}}, "bad")
with parameters(custom):
    assert lib.obm_param_text(b"[obm]\nax=0.42\nunknown=1")
    assert settings().ax == 0.53
    assert lib.obm_param_text(b"[obm]\netemp=4100") == 0
    assert settings().ax == 0.55

barrier = Barrier(2)


def worker(ax):
    with parameters({"obm": {"ax": ax}}):
        barrier.wait(timeout=5)
        assert settings().ax == ax


with ThreadPoolExecutor(2) as pool:
    list(pool.map(worker, [0.41, 0.51]))
assert lib.obm_param_is_default()
