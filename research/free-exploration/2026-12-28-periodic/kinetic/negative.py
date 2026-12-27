"""Cost of each inequality with the same trial columns. Rechoose only the energy margins."""

from estimate import (
    Q,
    need,
    polys,
    prove,
    trial,
    matrices,
    comparison,
    SHORT,
    LONG,
    supports,
    Poly,
    r,
    mon,
)
from margins import pen, cost_bound, suggest, budgets


def no_chord(R, loss):
    return polys(R, loss, Q(0))


def elementary(R, loss):
    A, C, _ = matrices()
    N = A[1]
    J = {a: c / 3 for a, c in N.items()}
    b = Poly(A[0][:13]) + loss * mon(12) * (3 - 2 * r * r / (R * R))
    return [
        f.drop(n)
        for f, n in comparison(
            A, C, J, trial(5, SHORT), trial(7, LONG), b, R, supports(R)["slope"], Q(0)
        )
    ]


def rejects(test, R, eps):
    try:
        prove(test, R, eps)
    except ArithmeticError:
        return
    raise ArithmeticError("incorrect witness accepted")


def main():
    print("R cost of energy comparison x1e9: elementary, exact moment, both")
    for R in map(Q, (".5", ".52", ".528")):
        values = []
        for fn in (elementary, no_chord, polys):
            loss = pen(R, fn)
            eps = cost_bound(R, fn(R, loss))
            values.append(int(eps * 10**9))
        need(values[0] > values[1] > values[2], "comparison")
        print(R, *values, flush=True)
    need(max(s for s, _ in budgets()) == Q(".00879"), "old threshold")
    for R in map(Q, (".529", ".53", ".531", ".535")):
        _, T, loss, eps, s, g, d = suggest(R)
        need(d > Q(".00879") and not s and not g, "unexpected route")
        print(R, T, loss, eps, "ceiling x1e12", -(-d * 10**12 // 1), "over budget", flush=True)
    R = Q(".528")
    q = polys(R, Q(".528035"))
    rejects(q, R, Q(".000474"))
    rejects(polys(R, Q(".52")), R, Q(".000474178"))
    print("rejected small bias and insufficient loss")


if __name__ == "__main__":
    main()
