"""Regenerate the shell and network comparisons and the quaternion examples."""

from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
PAIRS = ROOT.parents[1] / "2026-12-26-boundary" / "pairings"


def main():
    for path in (
        PAIRS / "surface_audit",
        PAIRS / "pauli",
        ROOT / "budget",
        ROOT / "check",
        ROOT / "slots",
    ):
        out = subprocess.check_output([sys.executable, "-BOS", str(path.with_suffix(".py"))], text=True)
        if out != path.with_suffix(".txt").read_text():
            raise ValueError(f"regenerated output differs for {path.name}")
        print(f"{path.name} matches ({len(out.splitlines())} lines)", flush=True)


if __name__ == "__main__":
    main()
