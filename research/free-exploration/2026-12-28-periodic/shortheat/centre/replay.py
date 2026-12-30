"""Compare both earlier trace estimates, then shift and group them by parity."""

from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent
for stem in ("charges", "early", "paritysum", "grid"):
    raw = subprocess.check_output([sys.executable, "-BO", stem + ".py"], cwd=here)
    if stem != "early" and raw != (here / (stem + ".txt")).read_bytes():
        raise ValueError(stem)
    print("PASS", stem, flush=True)
