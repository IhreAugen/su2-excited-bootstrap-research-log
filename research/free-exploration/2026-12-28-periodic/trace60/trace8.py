"""Rational heat bounds for the complete and positive short-flux traces."""

from functools import cache
import json
from pathlib import Path
import sys

from caps8 import D, Q, need, spec, tail, REFERENCE, LOWER, UPPER
from covers import enumerate_unions
from flux import counts
from forms8 import trial

sys.path.insert(0, str(D / "balance"))
from parity_heat import raised, census, geometry, exp_up, exponential, SCALE  # noqa: E402
from fourth import masks  # noqa: E402
from occupation import count, RHO, ORDER  # noqa: E402


@cache
def up(x):
    return Q(exponential(x)[1], SCALE)


@cache
def coverage():
    return enumerate_unions(masks())


def full(j):
    cover = coverage()
    return cover[j] if j < len(cover) else j


@cache
def ranks(path):
    R, left, *_, b = spec(path)
    v = []
    for (s, q), n in census().items():
        if q > 26:
            continue
        neg = bool(s & 1)
        if (s, q) == (0, 12):
            v.extend((b["0." + k], m, False) for k, m in [("6", 18), ("7", 18), ("3", 54)])
            continue
        if q == 6:
            need(s == 1, "short twist")
            key = "1.0"
        elif q > 18:
            key = "7.0" if s == 7 else f"{8 + q % 2}.18"
        elif q > 12 and s in (0, 1, 2):
            key = f"{s}.12"
        elif s in (2, 3, 6):
            key = f"{s}.0"
        else:
            need(s == 1 and q == 12, "sector")
            key = "1.6"
        v.append((b[key], n, neg))
    need(sum(n for x, n, g in v) == sum(n for (s, q), n in census().items() if q <= 26), "rank")
    return v


@cache
def records():
    return [(q, j, bool(s), n) for (q, j, s), n in counts().items() if q > 26]


def fourth_moment(R, q, j):
    # f and f2 bound how many plaquettes can lack a guaranteed unused edge.
    f = full(j)
    f2 = full(j + 4)
    Nmin = max(1, Q(5 * j - q, 2))
    g = min(4 * q, 12 * f + 4 * (q - 3 * Nmin))
    grad = min(4 * q, Q(3 * q, 4) + Q(5, 16) * g + 4 * f)
    V = Q(54 + f, 4)
    diagonal = Q(54 + 3 * f, 4)
    pairs = V * Q(52 + f2, 2)
    a = Q(3, 5) * R**2 * V
    need(g >= 0 and (V + Q(52 + f2, 2)) * R**2 >= 2 * a, "moment coefficient")
    M = grad * R**2 + R**4 * (diagonal + pairs) + (R**2 * V - a) ** 2
    return a, M


@cache
def parameters(path):
    obj = json.loads(path.read_bytes())
    deltas = list(map(Q, obj["hinges"]))
    shift = Q(obj["shift"])
    need(len(deltas) == 2 and min(deltas) > 0 and shift >= 0, "hinges")
    return deltas, shift


@cache
def finite(path, control):
    R, left, *_, levels = spec(path)
    delta, _ = parameters(path)
    result = []
    need(2 * LOWER * R * REFERENCE < Q(27, 4) + 54 * UPPER, "monotone")
    for q, j, neg, n in records():
        s = tail(R, q)
        m = levels[f"{8 + q % 2}.26"]
        z = max(s, m)
        gap = Q(q, 4) + LOWER * left**2 - z
        a, M = fourth_moment(R, q, j)
        if control == "old-moment":
            J = q // 3
            a = Q()
            M = 4 * q * R**2 + R**4 * Q((54 + J) * (182 + 3 * J), 16)
        den = (gap - 2) * (gap + 1) - a
        need(
            s > 0 and m - s <= 1 and gap >= 5 and den > 0 and 8 * (2 * gap - 1) <= 9 * den,
            "polynomial",
            q,
            j,
        )
        prob = M / (gap * (gap + 3) - a) ** 2 + Q(1, 10**6)
        result.append((s, m, delta[q % 2], n * prob, neg and control != "all-flux"))
    return result


def tangent(s, m, d, t, control):
    if control == "fixed":
        return (Q(11, 10) if s >= m else 1 + Q(2, 3) * t * (m - s)) * up(t * max(m, s))
    need(3 * t * d >= 4, "bend")
    y = max(Q(), 1 + (m - s) / d) * up(m * t)
    return y if s < m else max(y, Q(21, 20) * up(s * t))


@cache
def high_factor():
    """Unshifted fourth moment with q=61+x. Check every coefficient."""
    from forms8 import Poly

    x = Poly([0, 1])
    q = 61 + x
    slope = Q(".71") / REFERENCE
    need(
        slope / 4 >= Q(1, 6)
        and slope * (Q(61, 4) + 54 * UPPER) - LOWER * (Q(".8") ** 2 - Q(".7055") ** 2) >= 13,
        "high denominator",
    )
    h = 13 + x / 6
    upper = 4 * Q(".8") ** 2 * q + Q(".8") ** 4 * (54 + q / 3) * (182 + q) / 16
    proof = h * h * (h + 3) * (h + 3) / 64 - upper
    need(min(proof) > 0, "uniform high fourth moment")
    return Q(1, 64) + Q(1, 10**6)


def infinite(path, t):
    R, left, *_, levels = spec(path)
    delta, _ = parameters(path)
    need(all(tail(R, 61) > levels[f"{8 + p}.26"] + delta[p] for p in [0, 1]), "tail switch")
    fixed, cs = count()
    k = Q(3, 4) * (1 - R / REFERENCE)
    z = up(t * k)
    need(0 < z <= RHO, "radius")
    e = Q(2) / RHO**ORDER
    for c in reversed(cs):
        e = c + Q(-(-SCALE * e * z // 1), SCALE)
    extra = sum(n * up(t * tail(R, q)) for q, n in zip((61, 62), fixed[-2:], strict=True))
    return Q(21, 20) * (extra + e * up(t * tail(R, 63)))


@cache
def heat(path, t, control="new", detail=False):
    need(t >= 9 and Q(85, 4) * up(Q(18)) < Q(1, 10**6), "thermal domain")
    need(
        control in ("new", "all-flux", "old-moment", "fixed", "unlifted", "plain-tail"),
        "comparison",
    )
    need(Q(3, 4) <= Q(21, 20) * (Q(1) - Q(1, 3) + Q(1, 18) - Q(1, 162)), "tangent constant")
    pos = odd = Q()
    for y, n, neg in ranks(path):
        if neg:
            odd += n * up(t * y)
        else:
            pos += n * up(t * y)
    low = pos, odd
    for s, m, d, n, neg in finite(path, control):
        term = n * tangent(s, m, d, t, control)
        if neg:
            odd += term
        else:
            pos += term
    high = infinite(path, t) * (Q(22, 21) if control == "fixed" else 1)
    if control != "plain-tail":
        high *= high_factor()
    shift = parameters(path)[1]
    factor = up(shift * t) if control != "unlifted" else Q(1)
    if detail:
        print(
            "head+ head- layers+ layers- tail (ceil x1e12 before lift)",
            *[-(-k * 10**12 // 1) for k in (*low, pos - low[0], odd - low[1], high)],
        )
    return (pos + odd + high) * factor, (pos + high) * factor


def times(path, T, u, s, x, gamma, control="new", detail=False):
    p = Q(3, 2)
    e = tuple(Q(c, 10**9) for c in trial(path)["delta_1e9"])
    need(0 < e[2] < e[1] < e[0] and T >= u >= 9 and 0 < gamma <= 1, "data")
    h, hp = heat(path, u, control, detail)
    w = [exp_up(u * v / p) for v in e]
    total = (1 + h) * w[0]
    d = (1 + hp) * (w[0] + 2 * w[1] + w[2]) / 4
    need(1 <= d <= total <= 2 * d, "caps")
    budget = 1 + Q(exponential(x * u / T)[0], SCALE) - raised(d) - raised(total - d)
    f = p * heat(path, 2 * T, control)[0]
    return h, hp, budget, 2 * s - 2 * T * e[0] - f, 2 * gamma * s - 2 * T * e[2] - f


if __name__ == "__main__":
    path = Path(sys.argv[1])
    row = json.loads(Path(sys.argv[2]).read_text())
    s, x, ratio = [Q(row[k]) for k in ("budget", "start", "ratio")]
    print("T u full plus early late double (ceil x1e12 on upper bounds, floor on margins)")
    for a in sys.argv[3:]:
        T, u = map(Q, a.split(","))
        v = times(path, T, u, s, x, ratio, detail=True)
        print(
            T,
            u,
            *[-(-c * 10**12 // 1) for c in v[:2]],
            *[c * 10**12 // 1 for c in v[2:]],
            flush=True,
        )
