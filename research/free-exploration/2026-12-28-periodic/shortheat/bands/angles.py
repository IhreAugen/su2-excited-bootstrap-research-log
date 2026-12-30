"""Independently reconstruct the angular terms within a single flux sector."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "vertex"), str(HERE.parents[1] / "recouple")]
from histogram import test


if __name__ == "__main__":
    path = Path(sys.argv[1])
    test(path / "graph.txt", path / "pa.txt", False, charges=(path.name.encode(),))
