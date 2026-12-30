"""Reuse lift/integral.txt and the S30 spectrum. Recheck the Fourier
classes and both thermal estimates. Run lift/replay.py for the Haar inputs.
"""

from pathlib import Path
import subprocess, sys

HERE = Path(__file__).resolve().parent

if __name__ == "__main__":
    for name in ("classes", "cycles", "corners"):
        text = subprocess.check_output([sys.executable, "-BO", HERE / (name + ".py")])
        if text != (HERE / (name + ".txt")).read_bytes():
            print(text.decode(), flush=True)
            raise ArithmeticError(name)
        print("PASS", name, len(text), "bytes", flush=True)
