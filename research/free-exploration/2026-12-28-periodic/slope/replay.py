"""Build the short-box catalog from the archived projections. Run both certificates."""

import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse

HERE = Path(__file__).resolve().parent
PROJECTIONS = HERE.parent / "projections"


def run(script, table, log=None, *args):
    actual = subprocess.check_output([sys.executable, "-BOS", script, table, *args])
    if log and actual != (HERE / log).read_bytes():
        raise ValueError(log)
    print("PASS", script.name, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--projections", action="store_true", help="rebuild the original Haar integrals")
    opt = cli.parse_args()
    if opt.projections:
        subprocess.run(
            [sys.executable, "-BOS", PROJECTIONS / "replay.py", "--full", "--star"], check=True
        )
    with TemporaryDirectory() as d:
        catalog = Path(d) / "projected.json"
        run(PROJECTIONS / "combine.py", catalog)
        run(PROJECTIONS / "inverse.py", catalog)
        run(HERE / "bound.py", catalog, "bound.txt")
        run(HERE / "negative.py", catalog, "negative.txt")
        run(HERE / "rows.py", catalog, "rows.txt")
