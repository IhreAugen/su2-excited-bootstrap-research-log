"""Regenerate the selected sparse paths. Verification uses neither NumPy nor this file."""

from search import d, route, store, HERE
from pathlib import Path
import argparse

# Initial cost and desired exponent. These prescribe inequalities to prove.
TARGETS = [
    (0.001, 3.68),
    (0.002, 2.90),
    (0.003, 2.46),
    (0.004, 2.11),
    (0.005, 1.84),
    (0.006, 1.62),
    (0.007, 1.41),
    (0.008, 1.23),
    (0.00879, 1.10),
    (0.009, 1.06),
    (0.010, 0.90),
    (0.011, 0.75),
    (0.012, 0.60),
    (0.013, 0.44),
    (0.0135, 0.36),
    (0.014, 0.27),
    (0.01425, 0.225),
    (0.0145, 0.175),
    (0.01475, 0.117),
    (0.01485, 0.09),
    (0.0149, 0.075),
    (0.01495, 0.059),
    (0.015, 0.04),
    (0.01501, 0.035),
    (0.01502, 0.031),
    (0.01503, 0.026),
    (0.01504, 0.021),
    (0.01505, 0.014),
]


def run(path):
    items = []
    for s, g in TARGETS:
        score, item = route(s, d.schedule(5, 7, 1.43, 4800), goal=g, freq=35)
        if score <= g or not item:
            raise ArithmeticError((s, g, score))
        print(s, g, item["sides"][-2], item["tail"], flush=True)
        items.append(item)
    store(path, items)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("path", type=Path, nargs="?", default=HERE / "paths.json")
    run(p.parse_args().path)
