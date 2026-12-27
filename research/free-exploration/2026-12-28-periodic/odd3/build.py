"""Use the ordinary-polynomial pressure kernel and signed-word witness on the odd cube."""

import os
import shlex
import sys
import subprocess
from pathlib import Path

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent / "periods"))
from compute import odd_split  # noqa:E402


def replace(template, old, new, count=1):
    if template.count(old) != count:
        raise RuntimeError(("changed source", old))
    return template.replace(old, new)


def witness():
    # Adapt the ambient lattice. The signed bijection search is unchanged.
    s = (BASE.parent / "slab" / "witness.cpp").read_text()
    for u, v, count in [
        ("x[0]%2", "x[0]%3", 1),
        ("55>", "82>", 2),
        ("<=54", "<=81", 1),
        ("f<54", "f<81", 1),
        ("288", "1296", 2),
        ("n<=14", "n<=15", 1),
        ("std::uint64_t taken", "__uint128_t taken", 1),
        ("std::uint64_t(1)", "__uint128_t(1)", 1),
    ]:
        s = replace(s, u, v, count)
    return s


def build(work, key, sanitize=False):
    flags = (
        ["-O1", "-g", "-fsanitize=address,undefined", "-fno-sanitize-recover=all"]
        if sanitize
        else ["-O3"]
    )
    cc = shlex.split(os.environ.get("CXX", "c++"))
    target = work / (key + ("_san" if sanitize else ""))
    src = target.with_suffix(".cpp")
    includes = []
    link = []
    if key == "ordinary":
        odd_split(src)
        src.write_text(replace(src.read_text(), "n<=14", "n<=15"))
        includes = shlex.split(os.environ.get("CPPFLAGS", ""))
        link = shlex.split(os.environ.get("LDFLAGS", ""))
        if Path("/opt/homebrew/include/gmpxx.h").exists():
            includes += ["-isystem", "/opt/homebrew/include"]
            link += ["-L/opt/homebrew/lib"]
        link += ["-lgmpxx", "-lgmp"]
    elif key == "witness":
        src.write_text(witness())
    elif key == "census":
        src = BASE / "census.cpp"
    else:
        raise ValueError(key)
    subprocess.run(
        [*cc, "-std=c++17", "-Wall", "-Wextra", *flags, *includes, src, *link, "-o", target], check=True
    )
    return target


if __name__ == "__main__":
    for key in sys.argv[2:]:
        build(Path(sys.argv[1]), key)
