"""Physical pressure test of two separated changes of the transverse edge.

Work in the x direction with open transverse coordinates. Each distinct
specified square carries two events. For the 2L term enumerate all ways of
distributing those events over the two copies before testing parity.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys
import argparse

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "periods"))
import compute  # noqa: E402
from wind import edges, canonical  # noqa: E402


def guard(ok, where):
    if not ok:
        raise ArithmeticError(where)


def longitudinal(x, e):
    y, z, k = e
    return (x, y, z), 3 - k


def example(L, kind, f):
    e = (0, 0, 1)
    faces = []
    for i in range(L):
        if i in (0, 2) and kind[i // 2] == "V":
            faces.extend((longitudinal(i, e), longitudinal(i, f)))
        else:
            faces.append(longitudinal(i, f if i < 2 else e))
            if i in (0, 2):
                faces.append(((i, 0, 0), 0))
    guard(len(set(faces)) == L + 2, "pairs")
    return faces


def wordlist(L, faces):
    labels = {}
    out = []
    for face in faces:
        row = []
        for ((x, y, z), k), s in zip(edges(face), (1, 1, -1, -1)):
            row.append(s * labels.setdefault((x % L, y, z, k), len(labels) + 1))
        out.append(tuple(row))
    return tuple(out)


def weight(L, faces):
    cols = wordlist(L, faces)
    small = canonical(cols * 2)
    tall = wordlist(2 * L, faces + [((x + L, y, z), k) for (x, y, z), k in faces])
    n = len(faces)
    terms = Counter({small: Q(1)})
    legal = 0
    for split in product(range(3), repeat=n):
        vals = tuple(w for w, k in zip(tall, split + tuple(2 - j for j in split)) for _ in range(k))
        if 1 in split:
            counts = Counter(abs(x) for w in vals for x in w)
            if any(k % 2 for k in counts.values()):
                continue
        sets = [set(map(abs, w)) for w in set(vals)]
        seen = sets.pop()
        while sets:
            other = next((s for s in sets if seen & s), None)
            if other is None:
                break
            sets.remove(other)
            seen |= other
        if sets:
            continue
        legal += 1
        terms[canonical(vals)] -= Q(1, 2)
    return {k: z for k, z in terms.items() if z}, legal


def build():
    test = []
    for L in [4, 5]:
        for kind, choice in [
            ("FF", "opposite"),
            ("FF", "corner"),
            ("VF", "corner"),
            ("FV", "corner"),
            ("VV", "corner"),
            ("VV", "line"),
        ]:
            f = {"line": (1, 0, 1), "opposite": (0, 1, 1), "corner": (0, 0, 2)}[choice]
            terms, n = weight(L, example(L, kind, f))
            test.append((L, kind, choice, n, terms))
    return test


def calculate(work):
    jobs = build()
    ids = {w: i for i, w in enumerate(sorted({w for *_, row in jobs for w in row}))}
    print("physical signed words", len(ids))
    feed = work / "pressure.in"
    with feed.open("x") as f:
        for w, i in ids.items():
            print(i, 0, len(w), *(c for row in w for c in row), file=f)
    return jobs, ids, feed


def check(work):
    jobs, ids, feed = calculate(work)
    for method in ("route", "moments"):
        compute.build(work, method)
        compute.execute(work, method, feed, work / (method + ".out"))
    raw = (work / "route.out").read_bytes()
    guard(raw == (work / "moments.out").read_bytes(), "electric representations")
    vals = {int(i): Q(c) for i, c in (line.split() for line in raw.decode().splitlines())}
    guard(set(vals) == set(ids.values()), "number")
    results = [sum(v * vals[ids[w]] for w, v in row.items()) for *_, row in jobs]
    reference = {
        int(n): Q(v)
        for n, _, v, *_ in (
            line.split() for line in (HERE.parent / "belt.txt").read_text().splitlines()[1:]
        )
    }
    for (L, kind, choice, n, row), val in zip(jobs, results):
        print(L, kind, choice, "lifts", n, "words", len(row), "value", val)
        guard(val == reference[L + 2], (L, kind, choice, val))
    print("Twelve word differences match the scalar return integral.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    work = parser.parse_args().work
    work.mkdir(exist_ok=True, parents=True)
    guard(not any(work.iterdir()), "use an empty directory")
    check(work)
