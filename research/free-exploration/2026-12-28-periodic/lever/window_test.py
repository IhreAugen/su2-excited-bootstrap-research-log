"""Propagate the accepted periods to the infinite-volume window comparison."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "anchors"))
from convergence import run  # noqa: E402

if __name__ == "__main__":
    run(HERE / "table.csv")
