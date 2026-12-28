"""Pass the accepted rows to the local-window verifier."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "anchors"))
if __name__ == "__main__":
    sys.path.insert(0, str(HERE.parent / "limit"))
    from convergence import run

    run(HERE / "table.csv")
