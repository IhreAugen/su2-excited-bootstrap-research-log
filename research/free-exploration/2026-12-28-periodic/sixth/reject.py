"""Check failures for the specified attempts only, keeping the proposed T, loss and epsilon."""

from candidate import HERE, Q, polys
from estimate import prove, tail, paths, need
from io import StringIO
from contextlib import redirect_stdout
import csv


def refusal(R, T, y, b, s):
    prove(polys(R, y), R, b)
    cost = T * b + Q(3, 2) * sum(tail(R, T))
    need(cost >= s, "not a refusal")
    print(R, T, "cost bound x1e12 (ceiling)", -(-cost * 10**12 // 1), "largest budget", s)


def damage():
    from verify import certify

    def test(last, what):
        try:
            with redirect_stdout(StringIO()):
                certify(StringIO("head\n" + ",".join(last) + "\n"))
        except ArithmeticError:
            print("rejected", what)
        else:
            raise ArithmeticError("mutation passed " + what)

    R, T, y, b, s, g = (HERE / "table.csv").read_text().splitlines()[-1].split(",")
    for key, k, val in [
        ("residual", 2, str(Q(y) / 2)),
        ("bias", 3, str(Q(b) / 2)),
        ("budget", 4, ".001"),
        ("gap", 5, str(Q(g) * 2)),
        ("time", 1, "10"),
    ]:
        row = [R, T, y, b, s, g]
        row[k] = val
        test(row, key)


if __name__ == "__main__":
    s = max(Q(p["budget"]) for p in paths())
    with (HERE / "unpassed.csv").open() as src:
        for line in list(csv.reader(src))[1:]:
            refusal(*map(Q, line), s)
    damage()
