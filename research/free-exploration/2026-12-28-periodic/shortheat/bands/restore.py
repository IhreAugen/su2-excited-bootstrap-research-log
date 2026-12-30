"""Independent inverse of the sector split. Read the source without
constructing an old-to-new map, and lift each shard edge back to the
original numbering. The common anchor edges are compared six times."""

from array import array
from contextlib import ExitStack
from pathlib import Path
import sys


def verify(condition, *args):
    if not condition:
        raise ArithmeticError(args)


def restore(root):
    with ExitStack() as stack:

        def graph(folder):
            f = stack.enter_context((folder / "graph.txt").open("rb"))
            n, N, b, s = map(int, next(f).split())
            verify(370 < n < N and b > 0 and s == 10**9, "header")
            return f, (n, N, b)

        data, (n, N, E) = graph(root)
        parts = {s: graph(root / str(s)) for s in range(8) if s not in (4, 5)}
        indices = {s: array("I") for s in parts}
        charge = bytearray()
        for i in range(N):
            row = next(data).split(maxsplit=1)
            sector = int(row[1].split(None, 2)[1])
            charge.append(sector)
            verify(int(row[0]) == i, "order", i)
            for s in parts if i < 370 else (sector,):
                stream, (low, all_ids, _) = parts[s]
                j, other = next(stream).split(maxsplit=1)
                old = indices[s]
                verify(
                    len(old) == int(j) < all_ids
                    and other == row[1]
                    and (i < n) == (len(old) < low),
                    "lifting",
                    i,
                    s,
                )
                old.append(i)
        seen = dict.fromkeys(parts, 0)
        common = 0
        for _ in range(E):
            i, j, w = map(int, next(data).split())
            verify(charge[i] == charge[j], "flux", i, j)
            shared = max(i, j) < 370
            common += shared
            for s in parts if shared else (charge[i],):
                x, y, k = map(int, next(parts[s][0]).split())
                back = indices[s]
                verify(
                    x >= 0 and y >= 0 and (back[x], back[y], k) == (i, j, w),
                    "bond",
                    i,
                    j,
                    s,
                )
                seen[s] += 1
        verify(not data.read() and sum(seen.values()) == E + 5 * common, "global count")
        for s, (f, (_, size, count)) in parts.items():
            verify(
                not f.read() and len(indices[s]) == size and seen[s] == count, "part", s
            )
        print(
            "original",
            n,
            N,
            E,
            "common bonds",
            common,
            "restored",
            sum(seen.values()) - 5 * common,
        )


if __name__ == "__main__":
    restore(Path(sys.argv[1]))
