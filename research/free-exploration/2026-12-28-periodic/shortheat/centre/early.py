"""Run the original sixteen-site programs with one earlier time.
Only the paths and the proposal point are changed in scratch copies.
"""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
PANEL = HERE.parent / "patch16"
PARAMS = (38, 201, 166567, 21426)


def modify(source, old, new):
    if source.count(old) != 1:
        raise ValueError(old)
    return source.replace(old, new)


def run(emit=False):
    with TemporaryDirectory() as tmp:
        base = Path(tmp)
        for name in ("samples", "replica", "ledger", "audit"):
            s = (PANEL / (name + ".py")).read_text()
            if name == "samples":
                s = modify(
                    s,
                    "Path(__file__).resolve().parent",
                    "Path(" + repr(str(HERE)) + ")",
                )
                s = modify(s, 'HERE / "pairs.cpp"', repr_path(PANEL / "pairs.cpp"))
                s = modify(s, "[(42, 205, 161876, 18871)]", repr([PARAMS]))
            if name in ("samples", "replica"):
                s = modify(
                    s,
                    'Z / "response" / f"case{k}.txt"',
                    repr_path(HERE) + ' / f"case{k}.txt"',
                )
            script = base / (name + ".py")
            script.write_text(s)
            raw = subprocess.check_output([sys.executable, "-BO", script])
            dst = HERE / (name + ".txt")
            if emit:
                with dst.open("xb") as out:
                    out.write(raw)
            elif raw != dst.read_bytes():
                raise ValueError(name)
            print("PASS", name, flush=True)


def repr_path(p):
    # pathlib.Path is imported by samples, replica exposes it via Z.
    return (
        "type(Z)(" + repr(str(p)) + ")" if p == HERE else "Path(" + repr(str(p)) + ")"
    )


if __name__ == "__main__":
    run(sys.argv[1:] == ["--emit"])
