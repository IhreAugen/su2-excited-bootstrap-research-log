"""Check both sides of the pressure interval. Optional full geometry and word regeneration."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import sys
import subprocess
import lzma

from support22 import HERE, need, read, verify

BASE = HERE.parent
STAR = BASE.parent / "2026-12-26-boundary" / "pressure"
SAMPLE = (
    0,
    1,
    2,
    5,
    9,
    16,
    37,
    106,
    208,
    354,
    605,
    971,
    1581,
    1926,
    1927,
    2754,
    3963,
    5952,
    6678,
    7531,
    8651,
    9180,
    9534,
    9697,
)


def run(name, *args):
    return subprocess.check_output([sys.executable, "-BO", HERE / (str(name) + ".py"), *args])


def match(name, script=None, *args):
    z = run(script or name, *args)
    need(z == (HERE / (name + ".txt")).read_bytes(), "comparison", name)
    print("PASS", name, flush=True)
    return z.decode("ascii").splitlines()


def primitive(folder, sanitize):
    result = run("rebuild", folder / "geometry", *(["--sanitize"] if sanitize else []))
    need(result == (HERE / "geometry.txt").read_bytes(), "graph and words")
    print("PASS coverage, census, all blocks and signed input", flush=True)


def words(folder, answers, method, sanitize, sample):
    from moments import feed, weights

    sys.path[:0] = [str(BASE / "eighth"), str(BASE / "straight")]
    from solver import build
    from generate import build as plain

    instructions = feed()
    sol = answers.splitlines(keepends=True)
    need(len(instructions) == len(sol) == len(list(weights())) and SAMPLE[-1] + 1 == len(sol), "words")
    picked = SAMPLE if sample else range(len(sol))
    if method in ("bracket", "polynomial"):
        exe = build(folder, method == "polynomial", method == "polynomial" or sample, sanitize)
    else:
        exe = plain(folder, method, sanitize)
    candidate = subprocess.check_output([exe, "7"], input=b"".join(instructions[j] for j in picked))
    need(candidate == b"".join(sol[j] for j in picked), "regeneration", method)
    print("PASS", method, len(picked), "sanitize", sanitize, sha256(candidate).hexdigest(), flush=True)


def graded(folder, archives):
    tmp = folder / "moments.txt"
    results = run("moments", archives, tmp)
    need(
        results == (HERE / "thermal.txt").read_bytes()
        and tmp.read_bytes() == (HERE / "moments.txt").read_bytes(),
        "connected",
    )
    print("PASS graded expansion and shared words", flush=True)


def test(folder, flags):
    answers = lzma.decompress((HERE / "waves.xz").read_bytes())
    raw = folder / "answers"
    raw.write_bytes(answers)
    graded(folder, raw)
    if flags.supplied:
        need(flags.supplied.read_bytes() == answers, "external replay")
        print("PASS external word archive", flush=True)
    match("lower")
    match("cycles")
    statuses = match("support", "support22")
    proof = match("pressure")
    match("response")
    match("angular")
    need(len(statuses) == len(proof) > 2, "witness count")
    if flags.alternate:
        audit = match("crosscheck")[1:]
        for a, b, c in zip(statuses[1:], proof[1:], audit, strict=True):
            need(
                a.split()[0] == b.split()[0] == c.split()[0] and b.split()[3:] == c.split()[3:],
                "margins",
                a,
            )
        print("PASS independent moments, matrix pencil and projected energy", flush=True)
    if flags.design:
        path = folder / "support.gz"
        run("propose", path)
        for key, pairs in read(path):
            verify(key, pairs)
        # Floating rounding need not be platform independent. Check all proposals against the operator.
        from design import trial
        from support22 import parameters

        for key in parameters():
            trial(key)
        print("PASS fresh pairs and trial vectors", flush=True)
    if flags.upstream:
        for script in ["verify", "audit"]:
            need(run(STAR / script) == (STAR / (script + ".txt")).read_bytes(), "star", script)
        print("PASS star and alternate star", flush=True)
    if flags.geometry or flags.sanitize:
        primitive(folder, flags.sanitize)
    if flags.sample or flags.sanitize:
        for method in ("bracket", "polynomial", "endpoint", "coordinate"):
            words(folder, answers, method, flags.sanitize, True)
    if flags.full:
        words(folder, answers, flags.full, False, False)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("alternate", "geometry", "sample", "sanitize", "design", "upstream"):
        p.add_argument("--" + name, action="store_true")
    p.add_argument("--full", choices=["bracket", "polynomial", "endpoint", "coordinate"])
    p.add_argument("--supplied", type=Path)
    with TemporaryDirectory() as root:
        test(Path(root), p.parse_args())
