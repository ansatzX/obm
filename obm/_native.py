"""Resolve both libraries from one build or installation."""
import os
from pathlib import Path


def _library_dir():
    package = Path(__file__).resolve().parent
    override = os.environ.get("OBM_LIB_DIR")
    candidates = [Path(override).expanduser().resolve()] if override else []
    candidates.extend((package / "lib", package.parent / "lib",
                       package.parent, package.parent / "build"))
    for directory in candidates:
        if all((directory / name).is_file() for name in ("libgxtb.so", "libobm.so")):
            return directory
    raise ImportError(
        "Cannot find libgxtb.so and libobm.so together. Set OBM_LIB_DIR. Searched "
        + ", ".join(map(str, candidates))
    )


LIB_DIR = _library_dir()
