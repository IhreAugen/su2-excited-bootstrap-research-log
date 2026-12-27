"""Finite-size pressure differences. Reuse the bulk GEOMETRY, never any energies.

Map every connected even-incidence multiset to a torus. Keep only those
maps which identify two distinct links. Supplement short tori by enumerating
closed mod-two surfaces that need not lift. See README.md.
"""

import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction as Q
from functools import cache
import gzip
from itertools import permutations, product
from pathlib import Path
import sys

BULK = Path(__file__).resolve().parents[2] / "2026-12-26-boundary" / "bulk"
sys.path.insert(0, str(BULK))
from orbits import canonical  # noqa: E402


def guard(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def step(x, d, s=1):
    v = list(x)
    v[d] += s
    return tuple(v)


def directions(a):
    return tuple(k for k in range(3) if k != a)


@cache
def edges(face):
    x, d = face
    i, j = directions(d)
    return ((x, i), (step(x, i), j), (step(x, j), i), (x, j))


def words(faces):
    ids = {}
    return tuple(
        tuple(
            sign * ids.setdefault(e, len(ids) + 1)
            for sign, e in zip((1, 1, -1, -1), edges(p), strict=True)
        )
        for p in faces
    )


class Torus:
    def __init__(self, L):
        self.L = L
        self.sites = list(product(range(L), repeat=3))
        self.faces = list(product(self.sites, range(3)))
        self.index = {f: i for i, f in enumerate(self.faces)}
        self.links = [tuple(self.project(e) for e in edges(p)) for p in self.faces]
        self.sides = defaultdict(set)
        for i, ls in enumerate(self.links):
            for e in ls:
                self.sides[e].add(i)
        self.touch = [set().union(*(self.sides[e] for e in ls)) for ls in self.links]
        guard(all(len(s) == 4 for s in self.sides.values()), "each edge has four faces")
        self.images = {}
        self.winding = {}

    def project(self, p):
        (x, y, z), i = p
        L = self.L
        return self.index[((x % L, y % L, z % L), i)]

    def relative(self, anchor, p):
        """Sixteen signed permutations putting the anchor normal last and its base at zero."""
        key = (anchor, p)
        if key in self.images:
            return self.images[key]
        x, d = self.faces[anchor]
        v, t = self.faces[p]
        ret = []
        for perm in permutations(directions(d)):
            perm = perm + (d,)
            for signs in product((-1, 1), repeat=3):
                w = tuple(
                    s * (v[k] - x[k]) + int(s < 0) * ((k != d) - (k != t))
                    for s, k in zip(signs, perm, strict=True)
                )
                ret.append(self.project((w, perm.index(t))))
        self.images[key] = tuple(ret)
        return self.images[key]

    def code(self, faces):
        counts = Counter(faces)
        choices = []
        # All maps to a minimal representative send some face with maximal
        # multiplicity to the reference square. Each map is counted once.
        top = max(counts.values())
        for p in counts:
            if counts[p] != top:
                continue
            cols = [self.relative(p, q) for q in faces]
            choices.extend(tuple(sorted(i)) for i in zip(*cols, strict=True))
        best = min(choices)
        return best, choices.count(best)

    def winding_components(self, shape):
        """Propagate link lifts through each component, checking consistency."""
        pending = set(shape)
        translates = {}
        count = 0
        wraps = False
        while pending:
            count += 1
            root = pending.pop()
            queue = [(root, self.faces[root])]
            seen = {}
            while queue:
                p, lift = queue.pop()
                if p in seen:
                    wraps |= seen[p] != lift
                    continue
                seen[p] = lift
                pending.discard(p)
                for e, z in zip(self.links[p], edges(lift), strict=True):
                    if e in translates:
                        wraps |= translates[e] != z
                        continue
                    translates[e] = z
                    for q in self.sides[e].intersection(shape):
                        face = self.faces[q]
                        base = edges(face)[self.links[q].index(e)][0]
                        position = tuple(x + y - b for x, y, b in zip(face[0], z[0], base, strict=True))
                        queue.append((q, (position, face[1])))
        return count, wraps

    def add(self, repr_, stab):
        if repr_ in self.winding:
            guard(self.winding[repr_] == stab, "stabilizer")
        else:
            self.winding[repr_] = stab

    def word(self, shape):
        ids = {}
        return tuple(
            tuple(
                s * ids.setdefault(e, len(ids) + 1)
                for e, s in zip(self.links[p], (1, 1, -1, -1), strict=True)
            )
            for p in shape
        )

    def cycles(self, nmax):
        """Dual cube bits plus three seam bits, all possibilities for L=2,3."""
        L = self.L
        guard(L in (2, 3), "short tori only")
        mask = (1 << (L * L)) - 1

        def bit(x, y):
            return 1 << ((x % L) * L + (y % L))

        cells = list(product(range(L), repeat=2))
        for hx, hy in product(range(2), repeat=2):
            local = {}
            for col in range(mask + 1):
                vertical = []
                for x, y in cells:
                    val = bool(col & bit(x, y))
                    if val ^ bool(col & bit(x - 1, y)) ^ bool(hx and x == 0):
                        vertical.append((x, y, 0))
                    if val ^ bool(col & bit(x, y - 1)) ^ bool(hy and y == 0):
                        vertical.append((x, y, 1))
                local[col] = vertical
            order = sorted(local, key=lambda k: len(local[k]))

            def visit(cols, cost):
                if len(cols) == L:
                    for twist in (0, mask):
                        end = cols[0] ^ cols[-1] ^ twist
                        n = cost + end.bit_count()
                        if n == 0 or n > nmax:
                            continue
                        surface = []
                        for z, c in enumerate(cols):
                            surface.extend(self.index[((x, y, z), d)] for x, y, d in local[c])
                            jump = (c ^ cols[z - 1]) if z else end
                            surface.extend(
                                self.index[((x, y, z), 2)] for x, y in cells if jump & bit(x, y)
                            )
                        guard(n == len(set(surface)) == len(surface), "dual map")
                        yield tuple(sorted(surface))
                    return
                for c in order:
                    curr = cost + len(local[c])
                    if curr > nmax:
                        break
                    if not cols:
                        if c & 1:
                            continue  # fix the global flip
                    else:
                        curr += (c ^ cols[-1]).bit_count()
                    if curr <= nmax:
                        yield from visit(cols + (c,), curr)

            yield from visit((), 0)

    def supplement(self, nmax):
        """Pairs can join several components of the initial odd set."""
        pending = defaultdict(dict)
        seen = Counter()
        order = Counter()
        for surface in self.cycles(nmax):
            n = len(surface)
            seen[n] += 1
            rep, s = self.code(surface)
            if rep not in pending[n]:
                pending[n][rep] = s
                order[n] += Q(48 * self.L**3, s)
        guard(seen == order, ("orbit count of cycles", self.L))
        print("odd surfaces", self.L, dict(sorted(seen.items())), flush=True)
        for n in list(pending):
            pending[n] = {k: s for k, s in pending[n].items() if self.winding_components(k)[1]}
        for n in range(1, nmax + 1):
            for rep, s in pending[n].items():
                comps, w = self.winding_components(rep)
                guard(w, ("missing winding", rep))
                if comps == 1:
                    self.add(rep, s)
                if n + 2 > nmax:
                    continue
                for p in set().union(*(self.touch[q] for q in rep)):
                    code, size = self.code(rep + (p, p))
                    pending[n + 2][code] = size


def read_frames(maximum):
    for name in ("shapes.csv", "fourteen/shapes.csv.gz"):
        if name.startswith("fourteen") and maximum < 14:
            continue
        path = BULK / name
        reader = gzip.open if path.suffix == ".gz" else open
        with reader(path, "rt") as f:
            for k, row in enumerate(csv.DictReader(f), start=1):
                n = int(row["n"])
                if n > maximum:
                    continue
                faces = []
                for code in row["faces"].split():
                    x, y, z, a, b = map(int, code.split("."))
                    faces.append(((x, y, z), 3 - a - b))
                guard(n == len(faces) and (n == 14) == name.startswith("fourteen"), "order")
                yield k, tuple(faces), Q(row["weight"])


def build(caps, out):
    out.mkdir(exist_ok=True, parents=True)
    graphs = {L: Torus(L) for L in caps}
    changes = defaultdict(Q)
    # Each coordinate weight in the input has already been divided by
    # three (spatial plaquette orientations). Here we do not read group ids.
    with (out / "lifts.csv").open("x") as f:
        print("L,n,bulk_row,weight,folded", file=f)
        for k, faces, q in read_frames(max(caps.values())):
            n = len(faces)
            ell = [L for L, b in caps.items() if 2 * L <= n <= b]
            if not ell:
                continue
            support = set(e for p in faces for e in edges(p))
            orig = None
            for L in ell:
                graph = graphs[L]
                if len({graph.project(e) for e in support}) == len(support):
                    continue
                folded = tuple(graph.project(p) for p in faces)
                rep, s = graph.code(folded)
                graph.add(rep, s)
                if orig is None:
                    orig = canonical(words(faces))
                changes[L, n, orig] -= q
                print(L, n, k, q, " ".join(map(str, rep)), file=f, sep=",")
    with (out / "shapes.csv").open("x") as f:
        print("L,n,stabilizer,weight,faces", file=f)
        for L, g in graphs.items():
            if L <= 3:
                g.supplement(caps[L])
            else:
                guard(caps[L] < 4 * L, "odd surface lift")
            for rep, s in sorted(g.winding.items(), key=lambda r: (len(r[0]), r[0])):
                guard(g.winding_components(rep) == (1, True), (L, rep))
                w = g.word(rep)
                guard(all(v % 2 == 0 for v in Counter(abs(i) for p in w for i in p).values()), rep)
                q = Q(16, s)
                changes[L, len(rep), canonical(w)] += q
                print(L, len(rep), s, q, " ".join(map(str, rep)), file=f, sep=",")
            print("winding", L, dict(sorted(Counter(map(len, g.winding)).items())), flush=True)
    unique = sorted({w for (L, n, w), v in changes.items() if v}, key=lambda w: (len(w), w))
    ids = {w: i for i, w in enumerate(unique)}
    with (out / "weights.csv").open("x") as f, (out / "pressure.in").open("x") as stream:
        print("L,n,id,weight", file=f)
        for (L, n, w), v in sorted(changes.items()):
            if v:
                print(L, n, ids[w], v, file=f, sep=",")
        for i, w in enumerate(unique):
            print(i, 0, len(w), *(z for p in w for z in p), file=stream)
    print(
        "net pressure words", len(unique), dict(sorted(Counter(map(len, unique)).items())), flush=True
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument("caps", nargs="*", help="pairs L:order")
    arg = ap.parse_args()
    caps = {int(k): int(v) for k, v in (s.split(":") for s in arg.caps)}
    if not caps:
        caps = {2: 10, 3: 14, 4: 14, 5: 14, 6: 14, 7: 14}
    guard(all(2 <= L <= 7 and 2 * L <= n <= 14 for L, n in caps.items()), caps)
    build(caps, arg.out)
