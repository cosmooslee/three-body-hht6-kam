#!/usr/bin/env python3
"""Compile _fast8d.c into _fast8d<EXT_SUFFIX> (same scheme as
three-body-kam/fast_engine/kam/build_ext.py).

Uses the zig cc shipped with the ziglang wheel (or $CC / cc / gcc / clang),
the FLINT headers in ../../fast_engine/_toolchain/{flint,gmpinc,mpfrinc}, and
links against the libflint that python-flint itself has mapped in the process.
"""
import os
import shutil
import subprocess
import sys
import sysconfig
from pathlib import Path

HERE = Path(__file__).resolve().parent
C_SRC = HERE / "_fast8d.c"
OUT = HERE / ("_fast8d" + sysconfig.get_config_var("EXT_SUFFIX"))
TC = HERE.parent.parent / "fast_engine" / "_toolchain"


def find_cc():
    for cand in (os.environ.get("CC"), "cc", "gcc", "clang", "zig"):
        if not cand:
            continue
        path = shutil.which(cand) if os.sep not in cand else cand
        if path and os.access(path, os.X_OK):
            if Path(path).name == "zig":
                return [path, "cc"]
            return [path]
    for z in (Path("/workspace/scratch/toolchain/ziglang/zig"),
              Path("/workspace/.local/lib/python3.12/site-packages/ziglang/zig")):
        if z.exists() and os.access(z, os.X_OK):
            return [str(z), "cc"]
    try:
        import ziglang  # noqa: F401
        z = Path(ziglang.__file__).parent / "zig"
        if z.exists():
            return [str(z), "cc"]
    except Exception:
        pass
    return None


def find_flint_lib():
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
    raise SystemExit("could not find libflint shipped by python-flint")


def main():
    verbose = "-v" in sys.argv
    cc = find_cc()
    if cc is None:
        raise SystemExit("no C compiler found")
    inc = TC / "flint"
    if not (inc / "flint.h").exists():
        raise SystemExit("FLINT headers missing at %s" % inc)
    lib = find_flint_lib()
    py_inc = sysconfig.get_paths()["include"]
    extra = ["-I", str(TC / "gmpinc"), "-I", str(TC / "mpfrinc")]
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
