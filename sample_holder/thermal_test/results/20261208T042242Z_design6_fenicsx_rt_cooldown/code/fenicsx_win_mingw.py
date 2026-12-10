"""Make cffi (FFCx JIT) build with MinGW-w64 gcc: this machine has no MSVC Build Tools.
FFCx passes the MSVC flag -std:c17 on win32 (gcc needs -std=c17), and libdolfinx (MSVC build) lays out
the ufcx structs without the complex kernels, so gcc must also define __STDC_NO_COMPLEX__.
gcc is taken from PATH, else from FENICSX_GCC_DIR, else C:/Strawberry/c/bin, and passed to distutils as an
absolute CC/CXX path: a library loaded later (gmsh / MPI) changes the process PATH, so a bare "gcc" is not found
by CreateProcess even though shutil.which still finds it."""
import os
import shutil

import cffi._shimmed_dist_utils as _sdu

if shutil.which("gcc") is None:
    for d in (os.environ.get("FENICSX_GCC_DIR", ""), r"C:\Strawberry\c\bin"):
        if d and os.path.isfile(os.path.join(d, "gcc.exe")):
            os.environ["PATH"] = d + os.pathsep + os.environ["PATH"]
            break
_gcc = shutil.which("gcc")
if _gcc and "CC" not in os.environ:
    os.environ["CC"] = _gcc.replace("\\", "/")
    os.environ["CXX"] = os.path.join(os.path.dirname(_gcc), "g++.exe").replace("\\", "/")

_orig = _sdu.Distribution.parse_config_files


def _parse(self, *a, **k):
    r = _orig(self, *a, **k)
    self.get_option_dict("build_ext")["compiler"] = ("fenicsx_win_mingw", "mingw32")
    for ext in self.ext_modules or []:
        ext.extra_compile_args = ["-std=c17" if x == "-std:c17" else x for x in ext.extra_compile_args]
        ext.extra_compile_args.append("-D__STDC_NO_COMPLEX__")
    return r


_sdu.Distribution.parse_config_files = _parse
