"""Recompute a fixed set of degree-16 words with both Haar metrics.

Accepted output includes the (7,9) split recovered at depth 9. Compare the
common (8,8) fields bytewise with the production stream if --raw is supplied.
"""

from argparse import ArgumentParser
from fractions import Fraction as Q
from tempfile import TemporaryDirectory
from pathlib import Path
from subprocess import check_output, run
import gzip

from check16 import DATA, SOURCES, need, source, materialize, digest
from pack16 import STREAMS, compiler
from solver import build

IDS = {
    "short": (0, 1, 17, 11105, 11423, 51390, 102781, 137041, 154171, 205560, 205561),
    "extra": (0, 1, 2167, 4335, 6502, 8668, 8669),
}


def sample(word, a, b, c):
    w = str(word).encode()
    rows = {}
    for line in (a, b, c):
        need(line.split()[0] == w, "index", word)
    _, price = c.split()
    for line in (a, b):
        values = {7: Q(), 8: Q()}
        seen = set()
        for item in line.split()[1:]:
            i, q, v = item.split(b":")
            i = int(i)
            q = int(q)
            need(
                i in (7, 8) and (i, q) not in seen and 12 <= q <= 4 * i * (i + 2) and not q % 2,
                "label",
            )
            seen.add((i, q))
            values[i] += Q(v.decode()) * q / 4
        need(values[8] == Q(price.decode()), "middle", word)
        rows[len(rows)] = values
    need(not rows[0][7] and rows[1][7] == rows[1][8], "other split", word)
    need([x for x in b.split()[1:] if x.startswith(b"8:")] == a.split()[1:], "depth", word)


def compare(base, data, tool, alternate, tag, split, output):
    words = source(tag).splitlines(keepends=True)
    keys = IDS[tag]
    need(tuple(sorted(set(keys))) == keys and keys[-1] == len(words) - 1, "sample set")
    raw = b"".join(words[i] for i in keys)
    results = {}
    for key in ("8", "9", "pressure"):
        value = check_output([tool, key], input=raw)
        if key != "pressure":
            need(value == check_output([alternate, key], input=raw), "Haar", tag, key)
        results[key] = value.splitlines(keepends=True)
    if not output:
        whole = materialize(data, tag)
    for i, a, b, c in zip(keys, *results.values(), strict=True):
        sample(i, a, b, c)
        if base:
            file = base / STREAMS[tag][0] / f"{i % split:04}.txt"
            need(a == file.read_bytes().splitlines(keepends=True)[i // split], "raw", tag, i)
        if not output:
            need(c == whole[i], "archive", tag, i)
    block = b"".join(results["9"])
    print(
        tag,
        len(keys),
        "fields",
        sum(len(r.split()) - 1 for r in results["9"]),
        "heat9",
        digest(block),
        "pressure",
        digest(b"".join(results["pressure"])),
        flush=True,
    )
    return block


def malformed(folder):
    tool = compiler(folder)
    raw = b"16 16\n" + 16 * b"1 0 0 0\n"
    test = folder / "malformed"
    test.mkdir()
    for i in range(16):
        (test / f"{i:04}.txt").write_text(f"{i} 8:12:1/3 8:14:-1/7\n")
    lines = check_output([tool, test], input=raw).decode().splitlines()
    need([r for r in lines if r.startswith("P ")] == [f"P {i} 1/2" for i in range(16)], "synthetic")
    for value in ("8:13:1/2", "8:32:3/6", "8:16:1 8:16:1/2", "8:322:1", "7:14:1", "8:12:1/0"):
        (test / "0000.txt").write_text("0 " + value + "\n")
        rc = run([tool, test], input=raw, capture_output=True)
        need(rc.returncode == 1 and rc.stderr.strip(), "rejection", value)
    print("PASS synthetic derivative and six malformed records", flush=True)


def samples(base, data, write):
    with TemporaryDirectory() as p:
        root = Path(p)
        malformed(root)
        tool = build(root)
        alternate = build(root, coordinates=True, validate=True)
        raw = b"".join(compare(base, data, tool, alternate, name, n, write) for name, n in SOURCES)
        if write:
            with write.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        else:
            need(raw == gzip.decompress((data / "samples16.gz").read_bytes()), "samples")
        print("PASS two depths, two Haar products and direct wave pressure", flush=True)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--raw", type=Path)
    p.add_argument("--data", type=Path, default=DATA)
    p.add_argument("--write", type=Path, help="create new gzip from solver outputs only")
    args = p.parse_args()
    samples(args.raw, args.data, args.write)
