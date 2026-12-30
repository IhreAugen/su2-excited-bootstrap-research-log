"""Thermal part only. Prerequisites are listed in LIFT.md."""

from pathlib import Path
import sys, subprocess

HERE = Path(__file__).resolve().parent

if __name__ == "__main__":
    for name in ("integral", "cross_integral", "lift_bound", "cross_thermal"):
        data = subprocess.check_output([sys.executable, "-BO", HERE / (name + ".py")])
        if data != (HERE / (name + ".txt")).read_bytes():
            print(data.decode(), flush=True)
            raise ValueError(name)
        print("PASS", name, len(data), "bytes", flush=True)
