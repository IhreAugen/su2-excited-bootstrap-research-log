"""Deduplicate the n<=15 prefix against the previously archived degree-seven columns.

Python standard library. The packed file stores only the fields on the new
right column (degree eight), one row per A word, including empty rows.
"""

from contextlib import ExitStack
from hashlib import sha256
import gzip
import lzma
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE / "sixteen"
sys.path.insert(0, str(HERE.parent / "fifth"))
from inputs5 import frozen  # noqa: E402
from extra_low import need, read  # noqa: E402


def feeds():
    yield frozen("feed.in")
    for n in [14, 15]:
        yield gzip.decompress((HERE.parent / "longer" / f"feed{n}.txt.gz").read_bytes())


def feed_check(parts, low=True):
    """Match literal signed tuples, never the corresponding integral values."""
    words = {}
    for source, data in parts:
        for line in data.splitlines():
            key, zero, n, word = line.split(None, 3)
            need(zero == b"0" and len(word.split()) == 4 * int(n), "word")
            token = (n, word)
            need(token not in words, "duplicate source", key)
            words[token] = (source, key)
    labels = read("feed.in") if low else unpack16("cube-feed.in")
    table = read("match.csv") if low else unpack16("cube-match.csv")
    weights = read("weights.csv") if low else unpack16("cube-weights.csv")
    extra = read("extra.in") if low else unpack16("cube-extra.in")
    unused = iter(extra.splitlines())
    j = 0
    visited = set()
    for i, (row, where, m) in enumerate(
        zip(labels.splitlines(), table.splitlines(), weights.splitlines()[1:], strict=True)
    ):
        idx, z, n, text = row.split(None, 3)
        k, d, a = m.split(b",")
        key = n, text
        need(int(idx) == i and k == idx and d == n and int(a) > 0 and z == b"0", "B", i)
        need(key not in visited, "repeated B", i)
        visited.add(key)
        if key in words:
            label, number = words[key]
        else:
            label = b"B"
            number, zero, other, w = next(unused).split(None, 3)
            need(int(number) == j and z == zero and n == other and w == text, "extra", i)
            j += 1
        need(where.split() == [label, number], "common", i)
    need(next(unused, None) is None and visited, "unused")
    print("words A B common extra", len(words), len(visited), len(visited) - j, j, flush=True)


def unpack16(name):
    return gzip.decompress((DATA / (name + ".gz")).read_bytes())


def prefix(base, pack=False):
    with ExitStack() as ctx:
        old = ctx.enter_context(lzma.open(HERE.parent / "tiers/seven.xz", "rb"))
        delta = ctx.enter_context(
            lzma.open(DATA / "plus8.xz", "xb" if pack else "rb", **({"preset": 4} if pack else {}))
        )
        for n, part in zip([13, 14, 15], feeds(), strict=True):
            path = base / f"eight{n}.out"
            total = 0
            sha = sha256()
            with path.open("rb" if pack else "xb") as f:
                for word in part.splitlines():
                    idx, _, deg, *_ = word.split()
                    degree = int(deg)
                    prev = next(old).split() if n != 15 else [idx]
                    need(prev[0] == idx and (degree <= 13 if n == 13 else degree == n), "old", idx)
                    if pack:
                        native = next(f)
                        terms = native.split()[1:]
                        keep = [idx] + [t for t in terms if degree - int(t.split(b":", 1)[0]) == 8]
                        delta.write(b" ".join(keep) + b"\n")
                    else:
                        keep = next(delta).split()
                    need(
                        keep[0] == idx
                        and all(degree - int(t.split(b":", 1)[0]) == 8 for t in keep[1:]),
                        "col",
                        idx,
                    )
                    raw = b" ".join(keep + prev[1:]) + b"\n"
                    if pack:
                        need(raw == native, "reassemble", idx)
                    else:
                        f.write(raw)
                    total += len(keep) - 1
                    sha.update(raw)
                if pack:
                    need(not f.read(), "trailing", n)
            print("A", n, total, sha.hexdigest(), flush=True)
        need(not old.read() and (pack or not delta.read()), "remaining")


def expand(base):
    d = base / "lower"
    d.mkdir()
    for name in ["extra.in", "match.csv", "weights.csv", "feed.in"]:
        with (d / name).open("xb") as f:
            f.write(read(name))
    with (base / "low460").open("xb") as f:
        f.write(read("heat"))
    prefix(base)


def check_maps():
    a, b, c = feeds()
    feed_check([(b"A", a), (b"A", b), (b"A15", c)])
    feed_check([(b"A", unpack16("short-feed.in"))], False)


if __name__ == "__main__":
    if sys.argv[1:2] == ["pack"]:
        prefix(Path(sys.argv[2]), True)
    else:
        check_maps()
        if len(sys.argv) > 1:
            expand(Path(sys.argv[1]))
