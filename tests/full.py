import json
from pathlib import Path

import numpy as np


def geom0(name):
    z, x = json.loads(Path(__file__).with_name("geometries.json").read_text())[name]
    return np.array(z, dtype=np.int32), np.array(x, dtype=float)
