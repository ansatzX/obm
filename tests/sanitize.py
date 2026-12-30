import subprocess

import numpy as np
from full import geom0

from obm import gxtb
from obm._native import LIB_DIR
from obm.basis import P, atomic, ints

for name in ["formaldehyde_0", "ethylene_0", "ammonia_0"]:
    z, x = geom0(name)
    a = gxtb.run(z, x, gradient=False)
    atoms = np.repeat(a["shell_atom"], 2 * a["shell_l"] + 1)
    f = ints(np.searchsorted(atoms, np.arange(len(z) + 1)))
    data = [
        ints([len(z), len(atoms), round(sum(a["occ"])) // 2]),
        z,
        f,
        x,
        np.array([P[i]["gam"] for i in z]),
        np.concatenate([atomic(i) for i in z]),
    ]
    subprocess.run(
        [LIB_DIR / "obm_sanitize"], input=b"".join(v.tobytes() for v in data), check=True
    )
