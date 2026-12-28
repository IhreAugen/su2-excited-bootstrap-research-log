"""Resolve magnetic winding classes before grouping identical Haar words."""

from pathlib import Path
from collections import Counter, defaultdict
from fractions import Fraction as Q
import gzip
import lzma
import sys
import argparse

ROOT = Path(__file__).resolve().parent
D = ROOT.parent
sys.path[:0] = [str(D / "fifth"), str(D / "slab")]
from inputs5 import frozen  # noqa: E402
from reduce import canonical, squares, require  # noqa: E402


def archive(name):
    return gzip.decompress((D / "longer" / name).read_bytes())


def feed():
    for n in [0, 15]:
        if n == 0:
            data = frozen("feed.in") + archive("feed14.txt.gz")
            sizes = (
                frozen("weights.csv")
                + (D / "longer" / "weights14.csv").read_bytes().partition(b"\n")[2]
            )
        else:
            data = archive("feed15.txt.gz")
            sizes = (D / "longer" / "weights15.csv").read_bytes()
        for t, (w, s) in enumerate(zip(data.splitlines(), sizes.splitlines()[1:], strict=True)):
            i, a, k, *edges = map(int, w.split())
            j, b, m = map(int, s.split(b","))
            require(t == i == j and b == k and not a and m > 0 and len(edges) == 4 * k, "labels")
            yield tuple(edges), k, m


def wind(faces):
    # Each stack is specified by one transverse coordinate pair.
    flags = []
    for normal in (1, 2):
        col = Counter(
            (f // 27, f // 3 % 3 if normal == 1 else f // 9 % 3) for f in faces if f % 3 == normal
        )
        bits = {col[x, y] % 2 for x in range(2) for y in range(3)}
        require(len(bits) == 1, "surface boundary")
        flags.append(bits.pop())
    return sum(flags)


def charges():
    plaquettes = squares()
    counts = defaultdict(Counter)
    rows = frozen("reps") + archive("orbits14.txt.gz") + archive("orbits15.txt.gz")
    for raw in rows.splitlines():
        n, h, *f = map(int, raw.split())
        require(n == len(f) and 0 < h <= 288 and 288 % h == 0 and min(f) >= 0 and max(f) < 54, "orbit")
        k = wind(f)
        if k:
            key = tuple(e for w in canonical(tuple(plaquettes[x] for x in f)) for e in w)
            counts[key][k] += 288 // h
    out = []
    for w, n, m in feed():
        c = counts.pop(w, Counter())
        require(c[1] + c[2] <= m and c[1] % 2 == 0, "charge multiplicity")
        out.append((m - c[1] - c[2], c[1], c[2]))
    require(not counts, "unknown classes")
    return out


def split(weights):
    # Keep i<=j<=7, and recover degree 15 from the separate energy recurrence.
    a = [defaultdict(Q), defaultdict(Q)]
    with lzma.open(D / "tiers" / "seven.xz", "rt") as left:
        right = iter(archive("pressure15.txt.gz").decode().splitlines())
        old = 0
        for i, ((w, n, m), (z, j, k)) in enumerate(zip(feed(), weights, strict=True)):
            require(z + j + k == m and min(z, j, k) >= 0, "weight range")
            if n == 15:
                t, u = next(right).split()
                require(int(t) == i - old, "degree 15")
                for tab, v in zip(a, (j, k)):
                    tab[0, 15, 0] += v * Q(u)
                continue
            old += 1
            idx, *cols = next(left).split()
            require(int(idx) == i, "overlap")
            if not j + k:
                continue
            for col in cols:
                power, q, v = col.split(":")
                x, y, e = int(power), n - int(power), int(q)
                require(1 <= x <= y <= 7 and e >= 12, "column")
                for tab, h in zip(a, (j, k)):
                    if h:
                        tab[x, y, e] += h * Q(v)
        require(next(left, None) is None and next(right, None) is None, "trailing input")
    return "".join(
        f"{d} {x} {y} {e} {v}\n" for d, t in enumerate(a, 1) for (x, y, e), v in sorted(t.items()) if v
    )


def run(dest, reference=None):
    val = charges()
    if reference:
        other = []
        for (w, n, m), line in zip(feed(), reference.read_text().splitlines(), strict=True):
            d, z, j, k, *edges = map(int, line.split())
            require(
                n == d and z + j + k == m and len(edges) == 4 * n and tuple(edges) == w, "word identity"
            )
            other.append((z, j, k))
        require(val == other, "independent grouping")
    raw = "".join(f"{i} {j} {k}\n" for i, (_, j, k) in enumerate(val) if j + k)
    combined = split(val)
    for n, s in (("charges.txt", raw), ("changes.txt", combined)):
        if dest:
            with (dest / n).open("x") as f:
                f.write(s)
        else:
            require((ROOT / n).read_text() == s, n)
    print(
        "words nontrivial mixed connected_and_pressure",
        len(val),
        len(raw.splitlines()),
        sum(sum(x > 0 for x in v) >= 2 for v in val),
        len(combined.splitlines()),
    )
    print("embeddings zero one both", *(sum(x) for x in zip(*val)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--reference", type=Path)
    args = parser.parse_args()
    run(args.out, args.reference)
