"""Second sign check. Enumerate the actual group images and test
an explicit bijection of the edges of each source to the proposed word.
Use a translated cut. The shape enumerator and the word integrals are shared.
"""

from collections import Counter, defaultdict
from tempfile import TemporaryDirectory
from pathlib import Path
from itertools import permutations, product
from functools import cache
import lzma
from flint import fmpq
from signs import HERE, C, need, shapes, moments, words


def actions():
    indices = list(product(range(2), repeat=3))
    for p in permutations(range(3)):
        for trans in indices:
            for rev in indices:
                which = []
                for a in range(24):
                    v, n = divmod(a, 3)
                    dst = [0] * 3
                    for k in range(3):
                        dst[p[k]] = (
                            indices[v][k] ^ trans[p[k]] ^ (rev[k] if n != k else 0)
                        )
                    which.append(3 * indices.index(tuple(dst)) + p[n])
                need(sorted(which) == list(range(24)))
                yield tuple(which)


def labels():
    f = []
    for site in range(8):
        for d in range(3):
            i, k = (d + 1) % 3, (d + 2) % 3
            a, b = site ^ (4 >> i), site ^ (4 >> k)
            f.append(
                (3 * site + i + 1, 3 * a + k + 1, -(3 * b + i + 1), -(3 * site + k + 1))
            )
    return f


@cache
def rotations(w):
    return [
        z[k:] + z[:k] for z in (w, tuple(-x for x in reversed(w))) for k in range(4)
    ]


def check_word(faces, word):
    src = Counter(faces)
    dst = list(Counter(word).items())
    need(len(src) == len(dst))

    def locate(i, left, mapping):
        if i == len(dst):
            return not left
        piece, count = dst[i]
        for w in left:
            if count != src[w]:
                continue
            for r in rotations(w):
                new = mapping.copy()
                for a, b in zip(piece, r, strict=True):
                    n = abs(a)
                    image = b if a > 0 else -b
                    if n in new:
                        if new[n] != image:
                            break
                    elif image in new.values() or -image in new.values():
                        break
                    else:
                        new[n] = image
                else:
                    if locate(i + 1, left - {w}, new):
                        return True
        return False

    need(locate(0, set(src), {}), "word map")


def direct(src):
    group = list(actions())
    need(len(set(group)) == 384)
    tags = []
    for f in range(24):
        v, d = divmod(f, 3)
        tags.append((1 << d) if v | (4 >> d) == 7 else 0)
    cuts = []
    for j in range(8):
        cuts.append([(-1) ** ((j & v).bit_count()) for v in range(8)])
    idx = {}
    for a, row in enumerate(moments.feed()):
        n, _, k, *edges = map(int, row.split())
        word = tuple(tuple(edges[t : t + 4]) for t in range(0, len(edges), 4))
        need(n == a and len(word) == k and word not in idx)
        idx[word] = n
    sums = [[0] * 8 for _ in idx]
    fs = labels()
    suggested = words.squares()
    seen = Counter()
    nembed = 0
    for line in src.read_text().splitlines():
        n, d, *r = map(int, line.split())
        views = {tuple(sorted(p[t] for t in r)) for p in group}
        need(len(views) * d == 384 and len(r) == n)
        seen[min(views)] += 1
        nembed += len(views)
        ref = words.canonical(tuple(suggested[t] for t in r))
        i = idx[ref]
        check_word([fs[t] for t in r], ref)
        counts = Counter()
        for x in views:
            mark = 0
            for f in x:
                mark ^= tags[f]
            counts[mark] += 1
        for j in range(8):
            sums[i][j] += sum(m * cuts[j][v] for v, m in counts.items())
    need(set(seen.values()) == {1})
    q = []
    for row, s in zip(
        (HERE / "signed7.txt").read_text().splitlines(), sums, strict=True
    ):
        v = list(map(int, row.split()))
        need(s == [v[j.bit_count()] for j in range(8)])
        q.append([s[j] for j in (0, 1, 3, 7)])
    print("shapes embeddings words", len(seen), nembed, len(q), flush=True)
    return q


def evaluate(coeff):
    data = defaultdict(lambda: [fmpq(0) for _ in range(4)])
    with lzma.open(C / "waves.xz", "rt") as f:
        for r, (line, word, w) in enumerate(zip(f, moments.feed(), coeff, strict=True)):
            i, *terms = line.split()
            n = len(word.split()[3:]) // 4
            need(r == int(i))
            for atom in terms:
                a, q, z = atom.split(":")
                key = (int(a), n - int(a), int(q))
                d = data[key]
                val = fmpq(z)
                for k, m in enumerate(w):
                    d[k] += m * val
    for j in range(4):
        path = C / "moments.txt" if not j else HERE / f"m{j}.txt"
        expected = {}
        for row in path.read_text().splitlines():
            i, k, q, a = row.split()
            expected[int(i), int(k), int(q)] = fmpq(a)
        need(expected == {k: v[j] for k, v in data.items() if v[j]}, j)
    print("PASS independent signs for all 8 twists and all charge layers")


if __name__ == "__main__":
    with TemporaryDirectory() as d:
        evaluate(direct(shapes(Path(d))))
