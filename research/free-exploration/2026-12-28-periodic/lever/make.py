"""Generate candidate weights with the same iteration as the constant-reference calculation."""

from operator_rows import targets, system, read, verify
from iterate import edges, propose
from pathlib import Path
import sys
import gzip


def make(path):
    data = read()
    graph = edges(data)
    with (
        Path(path).open("xb") as out,
        gzip.GzipFile(filename="", mode="wb", fileobj=out, mtime=0, compresslevel=6) as f,
    ):
        for case in targets():
            pairs, it, rho = propose(data, graph, case, forms=system)
            print(*case, it, round(rho, 8), flush=True)
            print("accepted", *verify(data, case, pairs, forms=system), flush=True)
            line = " ".join([*map(str, case), *(f"{u}:{v}" for u, v in pairs)])
            f.write((line + "\n").encode("ascii"))


if __name__ == "__main__":
    make(sys.argv[1])
