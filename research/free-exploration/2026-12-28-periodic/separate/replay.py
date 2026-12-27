"""Run the submitted paths and compare all reported numbers. No search is needed."""

import argparse
from pathlib import Path
import subprocess
import sys
import tempfile
import json

HERE = Path(__file__).resolve().parent


def check(script, expected, *args):
    data = subprocess.check_output([sys.executable, "-BO", HERE / (script + ".py"), *args])
    wanted = (HERE / expected).read_bytes()
    if args and data.startswith(b"orders ") and data.splitlines()[0].endswith(b"words 1237"):
        data = data.split(b"\n", 1)[1]
    if data != wanted:
        raise ArithmeticError((script, data[:250]))
    print("PASS", script, *args, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--alternate", action="store_true")
    parser.add_argument("--design", action="store_true")
    parser.add_argument("--operator", action="store_true")
    args = parser.parse_args()
    check("prove", "integer.txt")
    check("negative", "negative.txt")
    check("apply_bounds", "bounds.txt")
    if args.alternate:
        check("products", "balls.txt")
        check("apply_bounds", "bounds.txt", "--alternate")
    if args.design:
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "paths.json"
            subprocess.run([sys.executable, "-BO", HERE / "design.py", p], check=True)
            if json.loads(p.read_text()) != json.loads((HERE / "paths.json").read_text()):
                raise ArithmeticError("search differed; check the regenerated file independently")
            print("PASS design")
    if args.operator:
        subprocess.run(
            [sys.executable, "-BO", HERE.parent / "recouple" / "replay.py", "--full"], check=True
        )
