"""Replay window52 pressure, codimension-one comparison, interval, and negative controls."""

import argparse
import gzip
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


def require(ok, *details):
    if not ok:
        raise ArithmeticError(details)


def output(script, *args):
    return subprocess.check_output([sys.executable, "-B", HERE / (script + ".py"), *map(str, args)])


def match(script, *args, name=None):
    raw = output(script, *args)
    require(raw == (HERE / ((name or script) + ".txt")).read_bytes(), "output", script)
    print("PASS", name or script, flush=True)
    return [line.split() for line in raw.decode().splitlines()]


def primary():
    c = match("rows52")
    a = match("box_a")
    i = match("interval")
    match("controls")
    for row, arc in zip(a[1:], i[1:], strict=True):
        require(row[0] == arc[0] and row[1] == arc[4] and int(row[4]) > 0, "cross-reference")
    return c, a, i


def variants(c, i):
    cc = match("alternate")
    require(
        c[1][0] == cc[1][0] and c[1][4] == cc[1][1] and c[3][1:] == cc[1][3:], "pressure agreement"
    )
    ia = match("interval_alt")
    for row, arc in zip(i[1:], ia[2:], strict=True):
        require(row[0] == arc[0] and row[3:] == arc[2:], "gap agreement")
    print("PASS independent arithmetic agrees", flush=True)


def raw_tests(a, args, folder):
    sys.path.insert(0, str(HERE.parent / "filters"))
    from rebuild import run, compare, channels

    if args.raw:
        src = args.raw.resolve()
        compare(src, folder)
    else:
        src = run(folder, False)
    if args.channels:
        channels(folder, src)
    raw = match("box_a", "direct", src, name="raw")
    for first, second in zip(a[1:], raw[1:], strict=True):
        require(first[:3] == second[:3] and int(second[-1]) > 0, "raw A")
    print("PASS uncondensed A", flush=True)


def generate(folder):
    target = folder / "proposal"
    output("generate", target)
    require((target / "106.json").read_bytes() == (HERE / "106.json").read_bytes(), "new C")
    output("box_a", "search", folder / "short.gz")
    output("controls", "search", folder / "failed.gz")
    for src in [target / "106.gz", folder / "short.gz", folder / "failed.gz"]:
        require(
            gzip.decompress(src.read_bytes()) == gzip.decompress((HERE / src.name).read_bytes()),
            "weights differ",
            src.name,
        )
    print("PASS same candidates at release precision", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("alternate", "full", "channels", "design", "upstream"):
        cli.add_argument("--" + key, action="store_true")
    cli.add_argument(
        "--raw", type=Path, help="existing uncompressed A graph, skips its C++ generators"
    )
    args = cli.parse_args()
    c, a, i = primary()
    if args.alternate:
        variants(c, i)
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        if args.full:
            match("geometry")
        if args.full or args.channels or args.raw:
            raw_tests(a, args, folder)
        if args.design:
            generate(folder)
    if args.upstream:
        # Previous pressure at 3/2, angular comparison and short-box tables are upstream.
        for proc in ["../cube2/replay", "../lever/replay"]:
            output(proc, *(["--alternate"] if args.alternate else []))
            print("PASS", proc, flush=True)
