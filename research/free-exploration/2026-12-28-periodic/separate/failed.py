"""Diagnostic floating proposals which did not reach the intended tail."""

from design import Trial, choices, schedule


def probe(initial, ratio, s):
    seq = list(initial)
    while seq[-1] < 500:
        seq.append(max(round(ratio * seq[-1]), seq[-3] + 1, seq[-1]))
    curve = Trial(s)
    for b in seq:
        try:
            curve.step(b, staggered=True)
        except ArithmeticError:
            return b
    raise ArithmeticError("a candidate now reaches 500")


if __name__ == "__main__":
    for s in [0.009, 0.010, 0.011, 0.012, 0.014, 0.016, 0.018, 0.02]:
        for init in (
            (4, 4, 5),
            (4, 5, 5),
            (4, 5, 6),
            (4, 4, 4, 5),
            (4, 4, 4, 6),
            (4, 4, 4, 6, 6, 6, 8),
        ):
            for c in [1.1, 1.125, 1.15, 1.175, 1.2]:
                print(s, init, c, "-", probe(init, c, s), flush=True)
    print(".0088 best", choices(0.0088, schedule(6, 9, 1.43))[0])
