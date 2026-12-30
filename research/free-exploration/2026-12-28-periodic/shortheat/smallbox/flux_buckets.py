"""Lossless bucketing of a regenerated, audited C graph by flux weight.
All intermediate files in the supplied (new) directory are scratch.
"""

from contextlib import ExitStack
from pathlib import Path
from array import array
import sys


def require(ok, *args):
    if not ok:
        raise ValueError(args)


def split(raw, work):
    work.mkdir()
    with (raw / "graph.txt").open("rb") as f:
        n, N, M, S = map(int, next(f).split())
        require(0 < n < N and S == 10**9)
        size = array("H")
        kind = array("B")
        energy = array("B")
        for i in range(N):
            a, m, b, e, _ = next(f).split(maxsplit=4)
            require(int(a) == i and 0 <= int(b) < 8)
            size.append(int(m))
            kind.append(int(b).bit_count())
            energy.append(int(e))
        with (work / "meta.bin").open("xb") as out:
            for a in [size, kind, energy]:
                a.tofile(out)
        with ExitStack() as ctx:
            bonds = [ctx.enter_context((work / f"b{s}").open("xb")) for s in range(4)]
            cnt = [0] * 4
            for line in f:
                i, j, w = map(int, line.split())
                require(0 <= i < n and 0 <= j < N and w > 0 and kind[i] == kind[j])
                k = kind[i]
                cnt[k] += 1
                bonds[k].write(line)
            require(sum(cnt) == M)
    with (raw / "pc.txt").open("rb") as f, ExitStack() as ctx:
        pc = [ctx.enter_context((work / f"p{s}").open("xb")) for s in range(4)]
        last = -1
        for line in f:
            i = int(line.partition(b" ")[0])
            require(last <= i < n)
            pc[kind[i]].write(line)
            last = i
    (work / "size").write_text(" ".join(map(str, [n, N, *cnt])) + "\n")
    print("buckets", n, N, cnt, flush=True)


def meta(work):
    n, N, *cnt = map(int, (work / "size").read_text().split())
    m, k, q = array("H"), array("B"), array("B")
    with (work / "meta.bin").open("rb") as f:
        for a in [m, k, q]:
            a.fromfile(f, N)
        require(not f.read())
    return n, N, m, k, q


if __name__ == "__main__":
    split(*map(Path, sys.argv[1:]))
