"""Audit degree seventeen using only Python integers and fractions."""

from pathlib import Path
from fractions import Fraction as Q
from collections import defaultdict, Counter
from hashlib import sha256
import gzip

HERE = Path(__file__).resolve().parent
DATA = HERE / "seventeen"


def need(test, *message):
    if not test:
        raise ValueError(message)


def source(n):
    return gzip.decompress((DATA / (n + ".gz")).read_bytes())


def read_words(data):
    seen = set()
    for i, line in enumerate(data.splitlines()):
        k, z, n, *edges = map(int, line.split())
        word = tuple(edges)
        need(k == i and z == 0 and n == 17 and len(word) == 68 and word not in seen, "header", i)
        seen.add(word)
        occurrences = Counter(map(abs, word))
        need(all(j > 0 and not (v % 2) for j, v in occurrences.items()), "parity", i)
        faces = [set(map(abs, word[j : j + 4])) for j in range(0, 68, 4)]
        need(all(len(f) == 4 for f in faces), "face")
        group = faces.pop()
        while faces:
            rest = [u for u in faces if not group & u]
            need(len(rest) < len(faces), "component")
            group = group.union(*(u for u in faces if u & group))
            faces = rest
        yield word


def coefficients(raw, pressure):
    for i, (line, c) in enumerate(zip(raw.splitlines(), pressure.splitlines(), strict=True)):
        k, *words = line.split()
        y, p = c.split()
        need(str(i).encode() == k == y, "coefficient id", i)
        d = {}
        for field in words:
            j, e, t = field.split(b":")
            e, v = int(e), Q(t.decode())
            need(j == b"8" and e not in d and 12 <= e <= 320 and v, "support", i, e)
            d[e] = v
        expected = Q(p.decode())
        need(sum(e * v for e, v in d.items()) == 4 * expected, "pressure identity", i)
        yield d, expected


def topology(name, size):
    # Project the mod-two cycle onto each coordinate plane, checking every column.
    L = (size, 3, 3)
    group = 288 if size == 2 else 1296
    total = 0
    reps = source(name + "-reps").splitlines()
    for row in reps:
        n, s, *faces = map(int, row.split())
        need(n == len(faces) == 17 and 0 < s <= group and not group % s, "stabilizer")
        total += group // s
        parity = [[0] * (L[(d + 1) % 3] * L[(d + 2) % 3]) for d in range(3)]
        for f in faces:
            need(0 <= f < 27 * size, "index")
            x = f // 27, f // 9 % 3, f // 3 % 3
            a, b = (f + 1) % 3, (f + 2) % 3
            parity[f % 3][x[a] * L[b] + x[b]] ^= 1
        need(all(len(set(v)) == 1 for v in parity), "open projection")
        flags = [v[0] for v in parity]
        need(flags[0] if size == 2 else sum(flags) == 1, "winding")
    return len(reps), total


def summarize(label, table):
    prefix = "short" if label == "A" else "cube"
    mult = source(prefix + "-weights.csv").splitlines()
    need(mult[0] == b"id,n,multiplicity", "header")
    count = 0
    result = Q()
    entries = defaultdict(Q)
    for i, (word, line) in enumerate(
        zip(read_words(source(prefix + "-feed.in")), mult[1:], strict=True)
    ):
        k, n, m = map(int, line.split(b","))
        need(i == k and m > 0 and n == 17, "weight")
        d, e = table[word]
        count += m
        result += m * e
        for a, v in d.items():
            entries[a] += m * v
    reps, raw = topology(prefix, 2 if label == "A" else 3)
    need(count == raw and result > 0, "total", label)
    check = "".join(f"8 9 {q} {v}\n" for q, v in sorted(entries.items()) if v)
    need(check == (DATA / (label + "17.txt")).read_text(), "heat table")
    need(f"17 {result}\n" == (DATA / (label + "17.energy")).read_text(), "direct sum")
    print(
        label,
        "orbits",
        reps,
        "signed",
        i + 1,
        "embedded",
        count,
        "nonzero",
        len(check.splitlines()),
        "floor_1e24",
        result * 10**24 // 1,
    )
    return result


def verify():
    table = {}
    index = {}
    for name, feed, values, energy in [
        ("A", "short-feed.in", "full17.heat", "plain17.out"),
        ("B", "cube-extra.in", "extra17.heat", "extra17.press"),
    ]:
        data = source(values)
        for i, (word, row) in enumerate(
            zip(read_words(source(feed)), coefficients(data, source(energy)), strict=True)
        ):
            need(word not in table, "repeated row")
            table[word] = row
            index[word] = (name, i)
        print(name, "evaluated", i + 1, "sha256", sha256(data).hexdigest(), flush=True)
    use = Counter()
    for word, row in zip(
        read_words(source("cube-feed.in")), source("cube-match.csv").splitlines(), strict=True
    ):
        key, i = row.split()
        need(index[word] == (key.decode(), int(i)), "cross identification")
        use[key] += 1
    need(use[b"B"] == sum(k == "B" for k, i in index.values()), "unused")
    print("common", use[b"A"], "extra", use[b"B"])
    a, b = [summarize(label, table) for label in "AB"]
    d = Q(3, 2) * a - b
    need(d < 0, "difference")
    print("floor_1e24(3A/2-B)", d * 10**24 // 1)


if __name__ == "__main__":
    verify()
