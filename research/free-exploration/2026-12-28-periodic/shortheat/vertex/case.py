"""High-flow and scalar contributions, evaluated with exact integers."""

from pathlib import Path
import sys
import shutil
from fractions import Fraction as Q
from tempfile import TemporaryDirectory


def inputs(z, raw, case, *, gradient=False, cut=60, checks=None):
    sys.path.insert(0, str(z / "cube60"))
    from check import verify_raw, setup

    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        verify_raw(root, raw, None, checks=checks)
        setup(root, gradient=gradient, cut=cut)
        for suffix in ["json", "gz"]:
            shutil.copyfile(case / ("case." + suffix), root / ("cluster." + suffix))
        sys.path.insert(0, str(root))
        from rows52 import geometry, need, input_data, diag, pairs, cost, CUT

        S, m, h, rows, parts, ids = geometry()
        key = input_data("cluster")
        lam, b, R, c = key
        print("pressure", lam, b, "vacuum", cost(key), flush=True)
        need(
            lam < Q(3, 2)
            and CUT == cut
            and min(h[i] for i in range(len(rows), len(h))) == cut + 2,
            "cut",
        )
        need(S == 10**9 and set(R) == set(h) - {0} and min(R.values()) > 0, "supports")
        d = {q: diag(lam, b, R, q) for q in R}
        A = {q: p * S // lam for q, (p, N, r) in d.items()}
        L = {q: -(-N * S // lam) for q, (p, N, r) in d.items()}
        U = {q: (p - N) * S // lam for q, (p, N, r) in d.items() if q > CUT}
        need(min(U.values()) > 0, "all high pivots")
        x = [0] * len(m)
        y = x.copy()
        n = len(rows)
        for i, (a, b) in zip(ids, pairs("cluster"), strict=True):
            need(0 <= b <= a and a > 0, "weights")
            x[i] = a
            y[i] = b
            for j, w in rows[i].items():
                if j >= n:
                    x[j] += m[i] * w * (a - b)
        count = 0
        for j in range(n, len(m)):
            if x[j]:
                s = m[j] * U[h[j]]
                r = 1 + x[j] // s
                need(s * r > x[j], "high")
                x[j] = y[j] = r
                count += 1
        base = {
            i: A[h[i]] * x[i] ** 2
            - L[h[i]] * y[i] ** 2
            - sum(w * (x[i] * x[j] - y[i] * y[j]) for j, w in rows[i].items())
            for i in ids
        }
        print(
            "low high scalar_nonpositive",
            len(ids),
            count,
            sum(v <= 0 for v in base.values()),
            flush=True,
        )
        return lam, x, y, base, rows
