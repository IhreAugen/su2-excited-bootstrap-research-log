"""Regression tests for missing states, unfavourable weights and endpoint choices."""

from classes import Rows
from fractions import Fraction as Q
from graph import margins, coefficients
from thermal import edges_tail
from basis import check
from unfold import audit, SOURCE
from combine import Catalog
import argparse
from pathlib import Path
import json
from tempfile import TemporaryDirectory


def rejects(label, fn, name):
    try:
        fn()
    except ArithmeticError as error:
        msg = error.args[0]
        check((msg[0] if type(msg) is tuple else msg) == name, msg)
        print(label, "rejected", name)
        return
    raise RuntimeError(label)


def tests(rows, catalog):
    rejects("no denominator", lambda: coefficients(Q(".57"), 2, Q(".1"), 0, Q(".081")), "complement")
    rejects("invalid thermal series", lambda: edges_tail(Q("0.25")), "long cycles")
    rejects(
        "pilot slope", lambda: margins(rows, Q(".4"), 0, Q("-.69"), Q(".37"), Q(".062")), "dominance"
    )
    with TemporaryDirectory() as d:
        dest = Path(d) / "weights.json"
        v = json.loads(SOURCE.read_text())
        v[0][1][0] = 0
        dest.write_text(json.dumps(v))
        rejects("missing row", lambda: audit(catalog, dest), "nonpositive witness")
        v[0][1] = [1] * len(v[0][1])
        dest.write_text(json.dumps(v))
        rejects("all ones", lambda: audit(catalog, dest), "unfolded margin")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("classes", type=Path)
    ap.add_argument("catalog", type=Path)
    args = ap.parse_args()
    tests(Rows.load(args.classes), Catalog.load(args.catalog))
