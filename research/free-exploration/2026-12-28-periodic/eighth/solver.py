"""Build the local dictionary evaluator in an external directory, retaining the exact arithmetic."""

from pathlib import Path
import argparse
import shlex
import subprocess
import os

HERE = Path(__file__).resolve().parent


def build(folder, coordinates=False, validate=False, sanitize=False):
    folder = Path(folder).resolve()
    folder.mkdir(parents=True, exist_ok=True)
    name = "polynomial" if coordinates else "bracket"
    name += ("_checked" if validate else "") + ("_san" if sanitize else "")
    inc = shlex.split(os.environ.get("CPPFLAGS", ""))
    libs = shlex.split(os.environ.get("LDFLAGS", ""))
    if Path("/opt/homebrew/include/gmpxx.h").is_file():
        inc += ["-isystem", "/opt/homebrew/include"]
        libs += ["-L/opt/homebrew/lib"]
    if coordinates:
        inc += ["-DMONOMIALS"]
    if validate:
        inc += ["-DVALIDATE"]
    opt = (
        ["-g", "-O1", "-fsanitize=address,undefined", "-fno-sanitize-recover=all"]
        if sanitize
        else ["-O3"]
    )
    exe = folder / name
    subprocess.run(
        [
            *shlex.split(os.environ.get("CXX", "c++")),
            "-std=c++17",
            "-Wall",
            "-Wextra",
            *opt,
            *inc,
            "-I",
            HERE.parent / "spinors",
            "-I",
            HERE.parent / "straight",
            HERE / "compute.cpp",
            *libs,
            "-lgmpxx",
            "-lgmp",
            "-o",
            exe,
        ],
        check=True,
    )
    return exe


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder")
    for k in ["coordinates", "validate", "sanitize"]:
        p.add_argument("--" + k, action="store_true")
    print(build(**vars(p.parse_args())))
