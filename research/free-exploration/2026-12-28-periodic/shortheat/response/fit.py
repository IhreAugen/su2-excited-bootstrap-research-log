"""Candidate search only. Run in the raw directory with arguments: output [slope:seed ...]."""

import sys
from pathlib import Path

Z = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Z / "vertex"))
sys.path.insert(0, str(Z.parent / "cube2"))


sys.path.insert(0, str(Z / "cube60"))
from check import once, WINDOW, TemporaryDirectory
import numpy as np
from aggr import layout, build
from search import trial, log

if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        root = Path(folder)
        tape = Path("pc.txt")
        gradient = True
        source = (WINDOW / "generate.py").read_text()
        source = (
            source[: source.index("from rows52")]
            + "from compact import operators,blocks\nfrom design import floating\n\n"
            + source[source.index("def preset(") :]
        )
        source = once(
            source,
            "s, m, q, rows, _, active = geometry()",
            "m,q,n,active,_,_,_ = operators()",
        )
        source = once(source, "m[len(rows) :]", "m[n:]")
        source = once(
            source,
            "z = np.minimum(r, factor * w / L)",
            """v = factor * w / L
            clamp = v > r
            diff = h - S[q] - L
            if np.any(diff[clamp]<=0):raise ValueError("nonpositive clamp")
            r[clamp]=(factor[clamp]*(p[clamp]-w[clamp])+eps)/diff[clamp]
            z = np.minimum(r, v)""",
        )
        source = once(source, "1e-12), 0.05", "1e-27), 0.05")
        source = once(
            source,
            "if i % 5 == 0 or (not change and i >= min(130, count - 10)):",
            "if i % 10 == 0 or i+1==count:",
        )
        source = once(source, "if change and i % 5 == 0:", "if change and i % 10 == 0:")
        source = once(source, "S[lo] += 0.085", "S[lo] += 0.16")
        source = once(source, "S[hi] += 0.085", "S[hi] += 0.16")
        if gradient:
            source = once(source, "float(BETA)) / float(STAR)", "24*0.50792) / 1.90")
        (root / "generate.py").write_text(source)
        sys.path.insert(0, str(root))
        import generate as g

        m, h, n, active, _, _, _ = g.operators()
        ids = np.full(len(m), -1, int)
        ids[active] = np.arange(len(active))
        ids[n:] = np.arange(len(active), len(m) - 2)
        log("graph", len(m), n, len(active))
        cap = 32
        out = Path(sys.argv[1])
        out.mkdir()
        items = layout(ids, cap, tape)
        g.reduction = build(items)
        log("layout", [(a[0], a[1]) for a in items])
        default = "1.19:0.12056"
        for name in sys.argv[2:] or [default]:
            a, b = map(float, name.split(":"))
            trial(a, b, out / str(round(a * 1000)))
