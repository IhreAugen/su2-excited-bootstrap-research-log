"""No floating proposal step. Rebuild from the archived connected moments.
The three shifts assume the S19 short spectrum and pressure certificates.
"""

from pathlib import Path
import subprocess, sys

HERE = Path(__file__).resolve().parent
if __name__ == "__main__":
    for stem in ("lower", "direct", "bounds", "segments", "rateshift"):
        args = [sys.executable, "-BO", HERE / (stem + ".py")]
        data = subprocess.check_output(args)
        if data != (HERE / (stem + ".txt")).read_bytes():
            print(data.decode(), flush=True)
            raise ArithmeticError(stem)
        print("PASS", stem, len(data), "bytes", flush=True)
