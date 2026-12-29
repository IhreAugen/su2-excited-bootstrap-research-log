"""Regenerate or check the degree-16 evidence against complete raw shards.

The reduction uses no pressure reference. The optional direct pass requires
exact byte equality on every word of the independently run pressure process.
"""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import lzma
import os
import shlex
import subprocess
from check16 import HERE, DATA, SOURCES, LABELS, source, need, digest, weights, ledger, materialize

STREAMS = {"short": ("heat_b", "press_b"), "extra": ("heat3", "press3")}


def compiler(work):
    inc = shlex.split(os.environ.get("CPPFLAGS", ""))
    libs = shlex.split(os.environ.get("LDFLAGS", ""))
    if Path("/opt/homebrew/include/gmpxx.h").exists():
        inc.extend(["-isystem", "/opt/homebrew/include"])
        libs.append("-L/opt/homebrew/lib")
    tool = work / "regroup"
    subprocess.run(
        [
            *shlex.split(os.environ.get("CXX", "c++")),
            "-std=c++17",
            "-Wall",
            "-Wextra",
            "-O3",
            *inc,
            HERE / "regroup16.cpp",
            *libs,
            "-lgmpxx",
            "-lgmp",
            "-o",
            tool,
        ],
        check=True,
    )
    return tool


def parts(base, tag, stride, mode):
    folder = base / STREAMS[tag][mode == "pressure"]
    feed = source(tag)
    words = feed.splitlines(keepends=True)
    setup = json.loads((folder / "input.json").read_bytes())
    need(
        setup == dict(mode=mode, source=digest(feed), split=stride, words=len(words)),
        "metadata",
        folder,
    )
    for k in range(stride):
        raw = (folder / f"{k:04}.txt").read_bytes()
        meta = json.loads((folder / f"{k:04}.json").read_bytes())
        indices = range(k, len(words), stride)
        sub = digest(b"".join(words[k::stride]))
        need(
            (k, len(indices), sub, digest(raw))
            == (meta["group"], meta["count"], meta["input"], meta["result"]),
            "chunk",
            tag,
            mode,
            k,
        )
        yield k, len(indices), sub, raw


def regroup(tool, base, tag, stride, mult, work):
    count = len(mult)
    params = [f"{count} {stride}"] + [" ".join(map(str, r)) for r in mult]
    output = work / (tag + ".out")
    with output.open("xb") as f:
        subprocess.run(
            [tool, base / STREAMS[tag][0]],
            input=("\n".join(params) + "\n").encode(),
            stdout=f,
            check=True,
        )
    pressure = [None] * count
    terms = [None] * stride
    blocks = []
    with output.open("rb") as f:
        for line in f:
            what, i, t, *etc = line.split()
            i = int(i)
            if what == b"P":
                need(0 <= i < count and not etc and pressure[i] is None, "pressure", i)
                pressure[i] = str(i).encode() + b" " + t + b"\n"
            elif what == b"N":
                need(0 <= i < stride and not etc and terms[i] is None, "terms", i)
                terms[i] = int(t)
            else:
                need(what == b"C" and len(etc) == 2, "block")
                q, v = etc
                blocks.append(f"{tag} {i} {LABELS[int(t)]} {int(q)} {v.decode()}\n")
    need(None not in pressure and None not in terms, "missing word")
    manifest = []
    for k, n, sub, raw in parts(base, tag, stride, "8"):
        p = digest(b"".join(pressure[k::stride]))
        manifest.append(f"{tag} {k} {n} {terms[k]} {sub} {digest(raw)} {p}\n")
    print(tag, "rows", count, "terms", sum(terms), "layers", len(blocks), flush=True)
    return manifest, blocks, b"".join(pressure)


def emit(dest, name, raw, create):
    path = dest / name
    if create:
        if name.endswith(".xz"):
            with lzma.open(path, "xb", preset=3) as f:
                f.write(raw)
        else:
            with path.open("xb") as f:
                f.write(raw)
    else:
        stored = path.read_bytes()
        if name.endswith(".xz"):
            stored = lzma.decompress(stored)
        need(raw == stored, "regroup", name)
    print(name, len(raw), digest(raw), flush=True)


def heat(base, data, create):
    manifest = []
    blocks = []
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        tool = compiler(work)
        for (tag, stride), m in zip(SOURCES, weights(), strict=True):
            ledger_rows, rows, pressure = regroup(tool, base, tag, stride, m, work)
            manifest += ledger_rows
            blocks += rows
            emit(data, tag + "-pressure16.xz", pressure, create)
    emit(data, "blocks16.xz", "".join(blocks).encode(), create)
    emit(data, "parts16.txt", "".join(manifest).encode(), create)


def direct(base, data):
    logs = ledger(data)
    for tag, stride in SOURCES:
        rows = materialize(data, tag)
        total = 0
        for k, n, sub, raw in parts(base, tag, stride, "pressure"):
            size, fields, inp, _, p = logs.pop((tag, k))
            need(
                size == n and sub == inp and p == digest(raw) and raw == b"".join(rows[k::stride]),
                "direct",
                tag,
                k,
            )
            total += size
        need(total == len(rows), "size", tag)
        print("PASS direct equals derivative", tag, total, "shards", stride, flush=True)
    need(not logs, "unused records")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("--data", type=Path, default=DATA)
    p.add_argument("--create", action="store_true", help="write new files, never overwrite")
    p.add_argument("--mode", choices=("both", "heat", "direct"), default="both")
    args = p.parse_args()
    if args.create:
        need(args.mode != "direct", "creation requires the heat stream")
        args.data.mkdir(exist_ok=True)
    if args.mode != "direct":
        heat(args.base, args.data, args.create)
    if args.mode != "heat":
        direct(args.base, args.data)
