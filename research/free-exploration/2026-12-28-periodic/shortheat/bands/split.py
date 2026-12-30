"""Partition a global graph by electric flux without losing the fixed pair-block IDs.
The first eight strand layers are copied in every file. All other labels
and all bonds involving them go to exactly one file."""

from array import array
from contextlib import ExitStack
from pathlib import Path
import sys

SECTORS = (0, 1, 2, 3, 6, 7)
PREFIX = 370


def need(ok, where):
    if not ok:
        raise ArithmeticError(where)


def split(root):
    with (root / "graph.txt").open("rb") as f, ExitStack() as stack:
        n, N, E, unit = map(int, next(f).split())
        need(PREFIX < n < N < 2**32 and unit == 10**9, "header")
        out = {}
        empty = b" " * 54 + b"\n"
        for s in SECTORS:
            folder = root / str(s)
            folder.mkdir()
            out[s] = stack.enter_context((folder / "graph.txt").open("xb"))
            out[s].write(empty)
        index = array("I")
        charge = bytearray()
        count = dict.fromkeys(SECTORS, PREFIX)
        edges = dict.fromkeys(SECTORS, 0)
        for i in range(N):
            if i == n:
                low = count.copy()
            line = next(f)
            label, _, sector, _, k, _ = line.split(maxsplit=5)
            s = int(sector)
            need(
                int(label) == i and (i < PREFIX) == (int(k) <= 8 if i < n else False),
                "label order",
            )
            charge.append(s)
            if i < PREFIX:
                index.append(i)
                for g in out.values():
                    g.write(line)
            else:
                j = count[s]
                index.append(j)
                count[s] += 1
                out[s].write(str(j).encode() + line[len(label) :])
        for _ in range(E):
            line = next(f)
            a, b, w = line.split()
            i, j = int(a), int(b)
            s = charge[i]
            need(0 <= i < n and 0 <= j < N and s == charge[j], "charge conservation")
            if i < PREFIX and j < PREFIX:
                for t in SECTORS:
                    edges[t] += 1
                    out[t].write(line)
            else:
                edges[s] += 1
                out[s].write(b"%d %d %s\n" % (index[i], index[j], w))
        need(not f.read(), "extra data")
        for s, g in out.items():
            header = f"{low[s]} {count[s]} {edges[s]} {unit}".encode()
            need(len(header) < len(empty), "header size")
            g.seek(0)
            g.write(header)
            print(s, header.decode(), flush=True)


if __name__ == "__main__":
    split(Path(sys.argv[1]))
