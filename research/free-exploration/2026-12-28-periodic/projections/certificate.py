"""Two endpoints prove two affine operator inequalities on a whole interval."""

from fractions import Fraction as Q
from pathlib import Path
import argparse
import json
from basis import check
from graph import margins, shift
from classes import Rows

START = Q(2, 5)
END = Q(57, 100)
ALPHA = tuple(Q(z) for z in (".062", ".062", ".081", ".076", ".081", ".076", ".062", ".075"))


def targets(R):
    check(START <= R <= END, "R")
    b, k, d = shift(R)
    t = Q(29, 25) - 2 * R
    nu = Q(21, 4) * k - d
    return nu - Q(1, 20), t, 6 * (k - t) - d - Q(3, 20)


def design(rows, dest):
    proof = []
    for R in [START, END]:
        m, t, c = targets(R)
        print("R", R, "mu", m, "t", t, "c", c)
        print("sector columns rounds largest_weight min_margin_floor_times_1e10")
        size = len(rows.ids)
        heat = [0] * size
        neutral = [0] * size
        for s in range(7):
            print(s, *margins(rows, R, s, m, Q(), ALPHA[s], witness=heat))
        print("neutral", *margins(rows, R, 0, c, t, ALPHA[-1], witness=neutral))
        check(min(heat) > 0 and max(neutral) > 0, "empty weights")
        proof.append([str(R), heat, neutral])
    with dest.open("x") as f:
        print(json.dumps(proof, separators=(",", ":")), file=f)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("rows", type=Path)
    ap.add_argument("weights", type=Path)
    opt = ap.parse_args()
    design(Rows.load(opt.rows), opt.weights)
