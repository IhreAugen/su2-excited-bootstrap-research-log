"""Replay the physical finite-group test and the exact asymptotic window constants."""

from pathlib import Path
from subprocess import run
import sys

HERE = Path(__file__).resolve().parent

for name in ("reflection", "windows"):
    out = run([sys.executable, "-BOS", HERE / (name + ".py")], check=True, capture_output=True)
    if out.stdout != (HERE / (name + ".txt")).read_bytes():
        raise ValueError(f"recorded result changed for {name}")
    print(name, "ok", len(out.stdout), "bytes", flush=True)
