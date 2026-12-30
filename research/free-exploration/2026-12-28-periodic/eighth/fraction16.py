"""Check every pressure via the raw electric layers, using only the Python standard library.

Run with a directory prepared by replay16.py and containing all four results.
Distinct pressure and heat runs share their word encoding and integration engine.
"""

import argparse
from fractions import Fraction
from hashlib import sha256
import gzip
import lzma
from pathlib import Path

DATA = Path(__file__).resolve().parent / "sixteen"
GROUPS = {
    "short": ("short-feed.in.gz", "heat_b", "press_b", 512),
    "extra": ("cube-extra.in.gz", "heat3", "press3", 48),
}


def derivative(line, i):
    ident, *entries = line.split()
    if int(ident) != i or not line.endswith(b"\n"):
        raise ValueError(("heat row", i))
    total = Fraction(0)
    previous = 0
    for term in entries:
        column, tag, value = term.split(b":")
        q = int(tag)
        if column != b"8" or q <= previous or q % 2 or not 12 <= q <= 320:
            raise ArithmeticError(("unexpected layer", i, term))
        coeff = Fraction(value.decode("ascii"))
        if not coeff:
            raise ArithmeticError(("zero layer", i, q))
        # Each q records 4h. Keep the division outside the sum.
        total += q * coeff
        previous = q
    return total / 4, len(entries)


def verify(base, group):
    feed, heat, direct, stride = GROUPS[group]
    with gzip.open(DATA / feed, "rb") as stream:
        count = sum(1 for _ in stream)
    rows = [None] * count
    fields = 0
    for k in range(stride):
        name = f"{k:04}.txt"
        with (
            (base / heat / name).open("rb") as layers,
            (base / direct / name).open("rb") as pressure,
        ):
            for i, record, p in zip(range(k, count, stride), layers, pressure, strict=True):
                val, n = derivative(record, i)
                fields += n
                if p != f"{i} {val}\n".encode("ascii"):
                    raise ArithmeticError(("direct and derivative", group, k, i))
                rows[i] = p
    # Only now read the separately stored compact reference, in original word order.
    h = sha256()
    with lzma.open(DATA / (group + "-pressure16.xz"), "rb") as saved:
        for i, (p, q) in enumerate(zip(rows, saved, strict=True)):
            if p != q:
                raise ArithmeticError(("compact reference", i))
            h.update(p)
    print(
        "PASS",
        group,
        "words",
        count,
        "terms",
        fields,
        "pressure SHA-256",
        h.hexdigest(),
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    opt = parser.parse_args()
    for tag in GROUPS:
        verify(opt.base, tag)
