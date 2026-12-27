"""Recompute overlaps, signs, thermal tails and propagation with FLINT and Arb."""

import csv
from inputs5 import HERE, streams
from intervals import slab, verify_rows

if __name__ == "__main__":
    with (HERE / "entries.csv").open() as f:
        verify_rows(slab(*streams(), 13), csv.DictReader(f))
