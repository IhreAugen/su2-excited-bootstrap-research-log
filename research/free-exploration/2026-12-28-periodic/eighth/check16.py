"""Read the compact degree-16 evidence with Python integers and fractions only.

Assign each multiplicity by the literal ordered tuple of signed edges. The
published cross-reference table and the main assembly code are not used.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import gzip
import lzma
import argparse

HERE = Path(__file__).resolve().parent
DATA = HERE / "sixteen"
SOURCES = (("short", 512), ("extra", 48))
LABELS = ("A", "B", "1", "2")


def need(x, *why):
    if not x:
        raise ValueError(why)


def compressed(name):
    return gzip.decompress((DATA / (name + ".gz")).read_bytes())


def source(tag):
    return compressed("cube-extra.in" if tag == "extra" else tag + "-feed.in")


def key(row, i):
    name, z, n, word = row.split(None, 3)
    need(int(name) == i and z == b"0" and n == b"16", "feed", i)
    return word


def topology(tag):
    # The long-normal plane has 9 plaquettes. A closed projection is constant.
    size = 2 if tag == "short" else 3
    length = (size, 3, 3)
    order = 288 if size == 2 else 1296
    total = Counter()
    nr = 0
    for row in compressed(tag + "-reps").splitlines():
        n, s, *faces = map(int, row.split())
        need(n == len(faces) == 16 and 0 < s <= order and not order % s, "rep", nr)
        parity = [0, 0, 0]
        for f in faces:
            need(0 <= f < 27 * size, "bad site")
            x = f // 27, f // 9 % 3, f // 3 % 3
            d = f % 3
            a, b = (d + 1) % 3, (d + 2) % 3
            parity[d] ^= 1 << (length[b] * x[a] + x[b])
        for d, m in enumerate(parity):
            need(m in (0, (1 << (9 * size // length[d])) - 1), "projection", d, nr)
        k = sum(map(bool, parity))
        # 16 is even, so the yz parity is zero on A. On B two
        # winding planes would require at least 18 different faces.
        need(not parity[0] and (size == 2 or not k), "winding", nr, k)
        total[k] += order // s
        nr += 1
    print(
        tag,
        "orbits",
        nr,
        "embeddings",
        sum(total.values()),
        "classes",
        *[total[k] for k in range(3)],
        flush=True,
    )
    return total


def word_check(word):
    edges = tuple(map(int, word.split()))
    need(len(edges) == 64, "length")
    mult = Counter(map(abs, edges))
    need(
        min(mult) == 1 and max(mult) == len(mult) and all(v % 2 == 0 for v in mult.values()),
        "closed",
    )
    faces = [frozenset(map(abs, edges[k : k + 4])) for k in range(0, 64, 4)]
    need(all(len(g) == 4 for g in faces), "four edges")
    reached = faces.pop()
    while faces:
        prev = len(faces)
        left = []
        for f in faces:
            if reached.isdisjoint(f):
                left.append(f)
            else:
                reached = reached | f
        need(len(left) < prev, "disconnected")
        faces = left


def weights(test_words=False):
    """A,B,m1,m2 for both actual input streams. Each B row used exactly once."""
    short = {}
    extras = []
    charges = {}
    for r in (DATA / "charges16.txt").read_text().splitlines():
        i, c, d = map(int, r.split())
        need(
            i >= 0 and i not in charges and c >= 0 and c % 2 == 0 and d >= 0 and c + d > 0,
            "charges",
            i,
        )
        charges[i] = (c, d)
    for tag, _ in SOURCES:
        v = []
        for i, row in enumerate(source(tag).splitlines()):
            w = key(row, i)
            if test_words:
                word_check(w)
            need(w not in short, "duplicate", tag, i)
            short[w] = [0, 0, 0, 0]
            v.append(short[w])
        if tag == "short":
            A = v
        else:
            extras = v
    counts = Counter()
    for tag in ("short", "cube"):
        mass = compressed(tag + "-weights.csv").splitlines()
        need(mass[0] == b"id,n,multiplicity", "multiplicity")
        total = 0
        for i, (r, line) in enumerate(zip(source(tag).splitlines(), mass[1:], strict=True)):
            idx, n, m = map(int, line.split(b","))
            need(idx == i and n == 16 and m > 0, "weight", tag, i)
            row = short[key(r, i)]
            if tag == "short":
                c, d = charges.pop(i, (0, 0))
                need(row is A[i] and not row[0] and m >= c + d, "A", i)
                row[:] = [m, 0, c, d]
                for j, s in enumerate((m - c - d, c, d)):
                    counts[j] += s
            else:
                need(not row[1], "duplicate B", i)
                row[1] = m
            total += m
        if test_words:
            other = topology(tag)
            need(
                total == sum(other.values()) and (tag == "cube" or other == counts),
                "multiplicities",
                tag,
            )
    need(not charges and all(r[0] for r in A) and all(r[1] and not r[0] for r in extras), "surplus")
    found = iter(extras)
    for i, r in enumerate(source("cube").splitlines()):
        item = short[key(r, i)]
        if not item[0]:
            need(item is next(found), "order", i)
    need(next(found, None) is None, "extra")
    print("streams", len(A), len(extras), "shared", sum(r[1] > 0 for r in A), flush=True)
    return A, extras


def digest(raw):
    return sha256(raw).hexdigest()


def ledger(data):
    lines = (data / "parts16.txt").read_text().splitlines()
    result = {}
    for r in lines:
        tag, i, n, terms, a, h, p = r.split()
        k = tag, int(i)
        need(
            k not in result
            and int(terms) >= 0
            and all(len(bytes.fromhex(v)) == 32 for v in [a, h, p]),
            "ledger",
            k,
        )
        result[k] = int(n), int(terms), a, h, p
    return result


def materialize(data, tag):
    return lzma.decompress((data / (tag + "-pressure16.xz")).read_bytes()).splitlines(keepends=True)


def direct(data, weights):
    # Rebuild all input and pressure hashes. Heat hashes require the raw files.
    parts = ledger(data)
    q = defaultdict(Q)
    for (tag, n), charges in zip(SOURCES, weights, strict=True):
        words = source(tag).splitlines(keepends=True)
        rows = materialize(data, tag)
        need(len(words) == len(rows) == len(charges), "size", tag)
        fields = 0
        for i in range(n):
            size, terms, inp, heat, p = parts.pop((tag, i))
            need(
                size == len(words[i::n])
                and digest(b"".join(words[i::n])) == inp
                and digest(b"".join(rows[i::n])) == p,
                "shard",
                tag,
                i,
            )
            fields += terms
        null = 0
        for i, (line, m) in enumerate(zip(rows, charges, strict=True)):
            lab, val = line.split()
            v = Q(val.decode())
            need(line == f"{i} {v}\n".encode(), "spelling", i)
            null += not v
            for label, mult in zip(LABELS, m, strict=True):
                if mult:
                    q[tag, i % 16, label] += mult * v
        print(tag, "shards", n, "rows", len(rows), "zero", null, "heat terms", fields, flush=True)
    need(not parts, "surplus shards")
    return q


def partial(data, q):
    entries = defaultdict(Q)
    previous = {}
    for r in lzma.decompress((data / "blocks16.xz").read_bytes()).decode().splitlines():
        name, i, label, e, x = r.split()
        i, e, x = int(i), int(e), Q(x)
        k = name, i, label
        need(k in q and x and e % 2 == 0 and max(previous.get(k, 0), 11) < e <= 320, "layer", k, e)
        previous[k] = e
        entries[label, e] += x
        q[k] -= x * e / 4
    need(not any(q.values()), "pressure vs derivative by stream, residue and weight")
    p = {}
    expected = []
    for label in LABELS:
        p[label] = Q()
        stream = []
        for (g, e), v in sorted(entries.items()):
            if g != label or not v:
                continue
            p[label] += e * v / 4
            if label in ("A", "B"):
                stream.append(f"8 8 {e} {v}\n")
            else:
                expected.append(f"{label} 8 8 {e} {v}\n")
        if label in ("A", "B"):
            need("".join(stream) == (data / (label + "16.txt")).read_text(), "table", label)
            need(f"16 {p[label]}\n" == (data / (label + "16.energy")).read_text(), "energy", label)
        print(
            "weight",
            label,
            "nonzero",
            sum(bool(v) for (g, e), v in entries.items() if g == label),
            "pressure floor x1e24",
            p[label] * 10**24 // 1,
        )
    need("".join(expected) == (data / "changes16.txt").read_text(), "magnetic")
    for j in range(3):
        a = p["A"] - j * p["1"] - 2 * (j % 2) * p["2"]
        print(
            "seams",
            j,
            "A and (3A/2-B) floor x1e24",
            a * 10**24 // 1,
            (3 * a / 2 - p["B"]) * 10**24 // 1,
        )
    print("PASS weighted derivatives", len(q), "blocks")
    return entries


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=DATA)
    ap.add_argument("--geometry", action="store_true")
    ap.add_argument("--layout-only", action="store_true")
    args = ap.parse_args()
    inputs = weights(args.geometry)
    if not args.layout_only:
        partial(args.data, direct(args.data, inputs))
