"""Verify the 16-vertex trace step after colours/ and the C68+A44 spectra.
The first numerical route rebuilds the integer ring tables. The second
uses the Arb ring data from the upstream case42 certificate.
"""

from pathlib import Path
import subprocess
import sys

if __name__ == "__main__":
    cwd = Path(__file__).resolve().parent
    for name in ("cover", "samples", "replica", "ledger", "audit", "after"):
        print("checking", name, flush=True)
        text = subprocess.check_output(
            [sys.executable, "-BO", name + ".py"], cwd=cwd, text=True
        )
        print(text, end="", flush=True)
        if text != (cwd / (name + ".txt")).read_text():
            raise ArithmeticError(name)
    print("PASS 16-vertex cover, traces and propagation")
