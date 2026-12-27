"""Build two exact recurrences. The older trace code is patched only in a
temporary directory; the transformed C++ is retained there for inspection."""

from pathlib import Path
import argparse
import os
import shlex
import subprocess

HERE = Path(__file__).resolve().parent


def change(code, old, new):
    if code.count(old) != 1:
        raise ValueError(("source changed", old))
    return code.replace(old, new)


def trace_source(gram):
    template = (HERE.parent / "overlap" / "resolvent.cpp").read_text()
    source = change(
        template,
        '#define SU2_HARMONIC_KERNEL_ONLY\n#include "../../2026-12-26-boundary/bulk/route.cpp"',
        '#include "identify.hpp"',
    )
    source = change(
        source, "multiply(rhs,m,x,face[j],rem,cache);", "trace_product(rhs,m,x,face[j],rem,cache);"
    )
    source = change(source, "Q val=invert(rhs);", "condense(rhs); Q val=invert(rhs);")
    source = change(source, "n<=14", "n<=16")
    if not gram:
        source = change(source, "half=n/2;", "half=0;")
    return source


def compile_tool(work, name, sanitize=False):
    work = work.resolve()
    target = work / (name + ("_san" if sanitize else ""))
    source = HERE / "propagate.cpp"
    if name in ("trace", "trace_gram"):
        source = target.with_suffix(".cpp")
        source.write_text(trace_source(name == "trace_gram"))
    elif name != "propagate":
        raise ValueError(name)
    compiler = shlex.split(os.environ.get("CXX", "c++"))
    include = shlex.split(os.environ.get("CPPFLAGS", ""))
    link = shlex.split(os.environ.get("LDFLAGS", ""))
    if Path("/opt/homebrew/include/gmpxx.h").exists():
        include += ["-isystem", "/opt/homebrew/include"]
        link += ["-L/opt/homebrew/lib"]
    flags = (
        ["-g", "-O1", "-fsanitize=address,undefined", "-fno-sanitize-recover=all"]
        if sanitize
        else ["-O3"]
    )
    subprocess.run(
        [
            *compiler,
            "-std=c++17",
            "-Wall",
            "-Wextra",
            *flags,
            *include,
            "-I",
            HERE,
            source,
            *link,
            "-lgmpxx",
            "-lgmp",
            "-o",
            target,
        ],
        check=True,
    )
    return target


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path)
    ap.add_argument("names", nargs="+", choices=["trace", "trace_gram", "propagate"])
    ap.add_argument("--sanitize", action="store_true")
    opt = ap.parse_args()
    opt.directory.mkdir(parents=True, exist_ok=True)
    for name in opt.names:
        compile_tool(opt.directory, name, opt.sanitize)
