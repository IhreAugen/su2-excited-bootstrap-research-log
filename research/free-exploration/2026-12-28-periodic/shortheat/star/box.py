"""Discovery, reproducible integer weights and two exact row checks for A."""

import sys
from pathlib import Path
from table import HERE
from tape import verify
from angular_fit import generate
from lift_rows import read

if __name__ == "__main__":
    root, mode, out = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
    raw = root / "A41"
    tape = root / "pa.txt"
    graph = raw / "graph.txt"
    verify("A", tape)
    if mode == "discover":
        import multiplet.search as s
        from window_a import authenticate

        s.GRAPH = graph
        s.TAPE = tape
        authenticate(graph, 41)
        s.factors(out)
    elif mode == "weights":
        generate(read(41, raw), HERE / "factors.gz", out)
    elif mode in ("propose", "condensed"):
        from condensed import run

        run(raw, tape, out, HERE / "credits.gz", mode == "propose")
    elif mode == "direct":
        from direct import run

        run(graph, tape, out, HERE / "credits.gz")
    else:
        raise ValueError("unknown mode")
