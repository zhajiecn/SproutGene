"""Collect only the extension modules present in the target SciPy wheel."""
from importlib.util import find_spec

hiddenimports = ["scipy.special._ufuncs_cxx", "scipy.special._special_ufuncs"]
if find_spec("scipy.special._cdflib") is not None:
    hiddenimports.append("scipy.special._cdflib")
