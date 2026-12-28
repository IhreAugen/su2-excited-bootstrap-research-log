"""A dual test against every real scalar multiplier of a fixed electric level.

The comparison is restricted to the same star, cut, rounding and graph of norm
bounds. A negative result for this comparison does not bound the true gap above.
"""

from rows import Q, need, read, records, geometry, lcm, verify, LOWER


def ceiling(data, case, pairs, sector=0):
    scale, labels, rows, levels = data
    used, p, w, d = geometry(case, labels, levels)
    a = case[0] / scale
    ratios = {q: a * a / t for q, t in d.items()}
    den = lcm(*(v.denominator for v in [a, *p.values(), *w.values(), *ratios.values()]))
    P, W, U = ({q: int(den * v) for q, v in t.items()} for t in (p, w, ratios))
    A = int(den * a)
    low = {i: b for i, b in zip(used, pairs, strict=True) if labels[i][1] == sector}
    levels = sorted({labels[i][2] for i in low})
    n = len(levels)
    index = {q: j for j, q in enumerate(levels)}
    gram = [[0] * n for _ in levels]
    linear = [0] * n
    constant = norm = 0
    for i, (x, y) in low.items():
        m, _, e = labels[i]
        k = index[e]
        gram[k][k] += m * x * x * W[e]
        norm += m * x * x
        constant += m * x * x * P[e]
        g = 0
        for j, q, b in rows[i]:
            if j not in low:
                continue
            xj, yj = low[j]
            if q:
                g += U[q] * b * (xj - yj)
            else:
                t = m * x * A * b * xj
                gram[k][index[labels[j][2]]] -= t
                constant -= t
        linear[k] += m * x * g
        constant -= m * (x + y) * g
    need(n and norm and all(gram[i][j] == gram[j][i] for i in range(n) for j in range(n)), "symmetry")
    # Schur complement of [gram,linear; linear^T,-constant].
    B = [list(map(Q, row + [t])) for row, t in zip(gram, linear, strict=True)]
    B.append(list(map(Q, linear + [-constant])))
    for i in range(n):
        need(B[i][i] > 0, "pivot", i)
        for j in range(i + 1, n + 1):
            alpha = B[j][i] / B[i][i]
            for k in range(i + 1, n + 1):
                B[j][k] -= alpha * B[i][k]
    return n, -B[-1][-1] / (norm * den)


TEST = Q(".69794")
VALUE = Q(3, 100000)


def separation(data, pairs):
    from trace_bound import data as assembly, r, bilinear
    from combined import mon

    (_, N, H, W), _ = assembly()
    v = [mon(i) for i in range(7)]
    F = r * bilinear(W, v, v) - bilinear(H, v, v) - LOWER * r * r * bilinear(N, v, v)
    m = min(F.drop(2).bernstein(TEST))
    need(m > 0, "vacuum")
    need(Q(1, 2500) - VALUE > LOWER * (TEST - Q(".6979")) ** 2, "last chord")
    q = (TEST, "gap", VALUE)
    print("Rayleigh_x1e12", m * 10**12 // 1)
    print("positive", *q, *verify(data, q, pairs))
    for gap in [Q(4, 100000), Q(15, 100000)]:
        try:
            verify(data, (TEST, "gap", gap), pairs)
        except ArithmeticError as err:
            need(err.args[0][0] == "row", "control")
            print("failed pair", gap, "row", err.args[0][2])
        else:
            raise ArithmeticError("expected failure")
    n, value = ceiling(data, (TEST, "gap", Q(0)), pairs)
    need(value < 0, "level separation")
    print("exclusion", TEST, 0, n, -(-value * 10**12 // 1))


if __name__ == "__main__":
    data = read()
    print("R kind target sector variables ceil_max_x1e12")
    extra = None
    for case, pairs in records():
        for sector in [0] if case[1] == "ramp" else [0, 1]:
            n, value = ceiling(data, case, pairs, sector)
            print(*case, sector, n, -(-value * 10**12 // 1), flush=True)
        if case[:2] == (Q(".6979"), "gap"):
            extra = pairs
    separation(data, extra)
