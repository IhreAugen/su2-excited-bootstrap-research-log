"""Finite candidate lists that did not yield a witness within the iteration budget."""

from bound import Q, shift, classify, Catalog, margins
from pathlib import Path
import sys

if __name__ == "__main__":
    candidates = (
        ".075",
        ".062",
        ".070",
        ".068",
        ".072",
        ".078",
        ".080",
        ".083",
        ".065",
        ".060",
        ".055",
    )
    rows = classify(Catalog.load(Path(sys.argv[1])))
    print("alpha", *candidates)
    for R, penalty in ((".50", ".015"), (".54", ".03"), (".57", ".03")):
        r = Q(R)
        _, k, d = shift(r)
        tau = k - (d + Q(penalty)) / 6
        outcomes = {"negative diagonal": 0, "dominance": 0}
        for a in candidates:
            try:
                margins(rows, r, 0, Q(), tau, Q(a), maxiter=96)
            except ArithmeticError as error:
                if error.args[0][0] not in outcomes:
                    raise
                outcomes[error.args[0][0]] += 1
                continue
            raise ValueError(("unexpected witness", a, R))
        print(R, penalty, outcomes)
