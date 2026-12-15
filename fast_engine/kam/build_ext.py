#!/usr/bin/env python3
"""Compile the C acceleration core kam/_fast.c into kam/_fast.so.

The extension is compiled against the FLINT headers of the FLINT release that
python-flint ships (FLINT 3.6.0 for python-flint 0.9.0) and linked against the
libflint inside the python-flint wheel, so it performs exactly the arithmetic of
the Python engine.  At import time the wheel's libflint is already mapped into
the process, which satisfies the NEEDED entry.

A C compiler is required.  This module looks for (in order) $CC, cc, gcc, clang
and the Zig compiler shipped by the `ziglang` wheel (which needs no root and is
what the benchmark machine used).  The FLINT / GMP / MPFR headers are located in
$FLINT_INC (default: the FLINT source tree used to build this engine) or taken
from a source tarball the caller unpacked.

Usage:  python build_ext.py [--verbose]
"""

import os
import shutil
import subprocess
import sys
import sysconfig
from pathlib import Path

HERE = Path(__file__).resolve().parent
C_SRC = HERE / "_fast.c"
OUT = HERE / ("_fast" + sysconfig.get_config_var("EXT_SUFFIX"))


def find_cc():
    for cand in (os.environ.get("CC"), "cc", "gcc", "clang", "zig"):
        if not cand:
            continue
        path = shutil.which(cand) if os.sep not in cand else cand
        if path and os.access(path, os.X_OK):
            if Path(path).name == "zig":
                return [path, "cc"]
            return [path]
    # ziglang wheel
    try:
        import ziglang  # noqa: F401

        z = Path(ziglang.__file__).parent / "zig"
        if z.exists():
            return [str(z), "cc"]
    except Exception:
        pass
    return None


def find_flint_lib():
    """Absolute path of the libflint shared object shipped by python-flint."""
    import flint

    root = Path(flint.__file__).resolve().parent.parent
    for d in sorted(root.glob("python_flint.libs")):
        libs = sorted(d.glob("libflint*.so*"))
        if libs:
            return libs[0]
    for d in sorted(root.glob("*flint*.libs")):
        libs = sorted(d.glob("libflint*.so*"))
        if libs:
            return libs[0]
    raise SystemExit("could not find the libflint that python-flint ships")


def find_inc():
    inc = os.environ.get("FLINT_INC")
    cands = []
    if inc:
        cands.append(Path(inc))
    cands += [
        HERE.parent / "_toolchain" / "flint",
        Path("/workspace/scratch/flintinc"),
    ]
    for c in cands:
        if (c / "flint.h").exists() and (c / "arb_poly.h").exists():
            return c
    raise SystemExit(
        "FLINT headers not found: set FLINT_INC to a directory holding flint.h, "
        "arb_poly.h, arf.h ... and the gmp.h / mpfr.h they include"
    )


def main():
    verbose = "-v" in sys.argv
    cc = find_cc()
    if cc is None:
        raise SystemExit("no C compiler found (set CC or pip install ziglang)")
    inc = find_inc()
    lib = find_flint_lib()
    py_inc = sysconfig.get_paths()["include"]
    # include dirs for the headers FLINT itself includes
    extra = []
    for sub in ("gmpinc", "mpfrinc"):
        p = HERE.parent / "_toolchain" / sub
        if p.exists():
            extra += ["-I", str(p)]
    if os.environ.get("GMP_INC"):
        extra += ["-I", os.environ["GMP_INC"]]
    if os.environ.get("MPFR_INC"):
        extra += ["-I", os.environ["MPFR_INC"]]
    cmd = cc + [
        "-O3", "-fPIC", "-shared", "-std=c99", "-fno-strict-aliasing",
        "-I", str(HERE), "-I", str(inc), "-I", py_inc, *extra,
        str(C_SRC), "-o", str(OUT),
        str(lib), f"-Wl,-rpath,{Path(lib).parent}", "-lm", "-lpthread",
    ]
    print(" ".join(cmd) if verbose else f"compiling {C_SRC.name} -> {OUT.name}")
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout)
        print(r.stderr)
        raise SystemExit("compile failed")
    if r.stderr.strip() and verbose:
        print(r.stderr)
    print("built", OUT)
    return 0


if __name__ == "__main__":
    sys.exit(main())
