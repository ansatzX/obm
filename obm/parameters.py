"""One native parameter transaction per public calculation."""

import ctypes as ct
import os
import re
from contextlib import contextmanager
from typing import NamedTuple

from ._native import LIB_DIR

lib = ct.CDLL(str(LIB_DIR / "libobm.so"))
lib.obm_param_load.argtypes = lib.obm_param_text.argtypes = [ct.c_char_p]
lib.obm_param_error.restype = ct.c_char_p
lib.obm_param_reset.restype = None
lib.obm_param_get.argtypes = [ct.c_int, ct.POINTER(ct.c_double)]


class Settings(NamedTuple):
    ax: float
    etemp: float
    etemp_retry: float
    one_center: float
    two_center: float


def settings(z=1):
    values = (ct.c_double * 5)()
    if lib.obm_param_get(int(z), values):
        raise ValueError(z)
    return Settings(*values)


def _number(value):
    if type(value) not in (float, int):
        raise ValueError("Expected numeric parameter")
    return str(value)


def _lines(data, section=""):
    children = []
    if section and (not data or any(not isinstance(v, dict) for v in data.values())):
        yield f"[{section}]"
    for key, value in data.items():
        if not isinstance(key, str) or not re.fullmatch(r"[A-Za-z0-9_]+", key):
            raise ValueError(f"Invalid parameter key {key!r}")
        path = f"{section}.{key}" if section else key
        if isinstance(value, dict):
            children.append((value, path))
            continue
        if path == "meta.name" and value == "OBM1":
            text = '"OBM1"'
        elif path == "obm.active_selector":
            if not isinstance(value, str) or value not in ("canonical", "mokit"):
                raise ValueError("Expected canonical or mokit active_selector")
            text = f'"{value}"'
        elif path == "obm.ci_solver":
            if not isinstance(value, str) or value not in ("auto", "dense", "davidson"):
                raise ValueError("Invalid ci_solver")
            text = f'"{value}"'
        elif path == "obm.two_body":
            if not isinstance(value, str) or value not in ("full", "srobm"):
                raise ValueError("Invalid two_body")
            text = f'"{value}"'
        elif isinstance(value, (tuple, list)):
            text = "[" + ", ".join(map(_number, value)) + "]"
        else:
            text = _number(value)
        yield f"{key} = {text}"
    for child, path in children:
        yield from _lines(child, path)


@contextmanager
def parameters(param):
    if isinstance(param, dict):
        rc = lib.obm_param_text("\n".join(_lines(param)).encode())
    else:
        if param is not None and not isinstance(param, (str, os.PathLike)):
            raise ValueError("Expected parameter file or dictionary")
        path = None if param is None else os.fsencode(param)
        if path and b"\0" in path:
            raise ValueError("Invalid parameter path")
        rc = lib.obm_param_load(path)
    if rc:
        raise ValueError(lib.obm_param_error().decode(errors="replace"))
    try:
        yield
    finally:
        lib.obm_param_reset()
