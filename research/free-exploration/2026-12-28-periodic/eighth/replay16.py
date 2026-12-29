"""Degree 16. Default verifies the compact tables. Full runs use explicit working paths."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys
from check16 import HERE, DATA, SOURCES, need, compressed
from pack16 import STREAMS

ARCHIVES = {
    "short": ("generated/16", ("feed.in", "weights.csv", "reps")),
    "cube": ("cube3/16", ("feed.in", "weights.csv", "reps", "extra.in", "match.csv")),
}
JOBS = {}
for tag, stride in SOURCES:
    for code, mode in zip(STREAMS[tag], ("8", "pressure")):
        src = "generated/16/feed.in" if tag == "short" else "cube3/16/extra.in"
        JOBS[code] = mode, src, stride


def layout(base, create):
    for tag, (folder, files) in ARCHIVES.items():
        root = base / folder
        if create:
            root.mkdir(exist_ok=True, parents=True)
        for name in files:
            raw = compressed(tag + "-" + name)
            file = root / name
            if create and not file.exists():
                with file.open("xb") as f:
                    f.write(raw)
            need(file.read_bytes() == raw, "word archive", tag, name)
    print("PASS degree-16 input streams, weights, representatives and map", flush=True)


def run(script, *args):
    subprocess.run([sys.executable, "-BO", HERE / (script + ".py"), *args], check=True)


def job(name, base, limit):
    # The public batch driver rechecks the retained digests and locks each
    # shard. Separate invocations may safely work in one prepared directory.
    mode, src, stride = JOBS[name]
    with TemporaryDirectory() as tmp:
        from solver import build

        tool = build(Path(tmp))
        run(
            "batch",
            tool,
            mode,
            base / src,
            base / name,
            "--split",
            str(stride),
            "--limit",
            str(limit),
        )


def record(name, args, suffix):
    raw = subprocess.check_output([sys.executable, "-BO", HERE / (name + ".py"), *args])
    if raw != (HERE / suffix).read_bytes():
        raise ArithmeticError((name, "output changed", raw.decode()))
    print("PASS", name, *args, flush=True)


def raw_check(base, all_streams):
    layout(base, False)
    run("pack16", base, "--mode", "both" if all_streams else "heat")
    with TemporaryDirectory() as folder:
        root = Path(folder)
        run("assemble8", base, root, "16", *(() if all_streams else ("--skip-direct16",)))
        for name in ("A16.txt", "A16.energy", "B16.txt", "B16.energy"):
            need((root / name).read_bytes() == (DATA / name).read_bytes(), "assembled", name)
        run("extra8", base, "16")
    print("PASS two assemblies and magnetic corrections, direct pressure", all_streams, flush=True)


def replay(opt):
    if opt.prepare:
        return layout(opt.prepare, True)
    if opt.solve:
        need(opt.part is not None and opt.limit >= 0, "select part and nonnegative limit")
        layout(opt.solve, False)
        return job(opt.part, opt.solve, opt.limit)
    need(opt.part is None and opt.limit == 0, "part and limit require --solve")
    record("check16", (), "check16.txt")
    if opt.geometry:
        record("check16", ("--geometry", "--layout-only"), "layout16.txt")
    if opt.samples:
        raw = opt.raw or opt.heat
        record("samples16", ("--raw", raw) if raw else (), "samples16.txt")
    if opt.raw or opt.heat:
        raw_check(opt.raw or opt.heat, bool(opt.raw))
    if opt.upstream:
        run("replay_prefix", "--prefix", "--signs")
        run("replay17")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    for flag in ("geometry", "samples", "upstream"):
        p.add_argument("--" + flag, action="store_true")
    actions = p.add_mutually_exclusive_group()
    for flag in ("prepare", "solve", "raw", "heat"):
        actions.add_argument("--" + flag, type=Path)
    p.add_argument("--part", choices=tuple(JOBS))
    p.add_argument("--limit", type=int, default=0, help="number of new batches, zero for all")
    args = p.parse_args()
    if (args.prepare or args.solve) and (args.geometry or args.samples or args.upstream):
        p.error("run preparation, integration and verification separately")
    if args.prepare and (args.part or args.limit):
        p.error("part and limit require --solve")
    replay(args)
