"""Rebuild the loop matrices, sign controls and both high-layer audits."""

from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent
out = b"".join(
    subprocess.check_output([sys.executable, "-BO", *args], cwd=here)
    for args in (["loops.py"], ["duals.py", "--alternate"], ["control.py"])
)
if out != (here / "check.txt").read_bytes():
    raise ValueError("replay mismatch")
print("PASS 324 loop pairs, rational field, 600 pivots and fixed-weight controls")
