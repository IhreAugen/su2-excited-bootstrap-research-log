"""Replay q<=44 with the commutator gain on the original 2 x 3 x 3 box.
Run serially. The default includes the independent global reconstruction.
--reuse points to a directory created by --keep. --rows-only trusts the
archived geometry hashes but still checks both exact row proofs.
"""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from table import HERE, Z, need
from bands.replay import SECTORS, make, geometry, inventory, run

C = Path(__file__).resolve().parent


def rows(root, tmp, which):
    run(Z / "response" / "replay.py", "--only", "summary")
    for s in which:
        bank = C / str(s)
        dest = tmp / f"pairs-{s}.gz"
        for mode in ("weights", "condensed", "direct"):
            run(
                C / "box.py",
                root / str(s),
                mode,
                dest,
                bank,
                ref=bank / (mode + ".txt"),
            )
        run(C / "control.py", root / str(s), dest, bank, ref=bank / "control.txt")
    run(C / "budget.py", ref=C / "heat.txt")
    run(C / "split_heat.py", ref=C / "split_heat.txt")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    io = p.add_mutually_exclusive_group()
    io.add_argument("--keep", type=Path)
    io.add_argument("--reuse", type=Path)
    how = p.add_mutually_exclusive_group()
    how.add_argument("--rows-only", action="store_true")
    how.add_argument("--geometry-only", action="store_true")
    p.add_argument("--sector", type=int, choices=SECTORS)
    a = p.parse_args()
    if a.rows_only and not a.reuse:
        p.error("--rows-only requires --reuse")
    if a.geometry_only and a.sector is not None:
        p.error("geometry is global")
    with TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        root = (a.keep or a.reuse or tmp / "A44").resolve()
        if not a.reuse:
            make(root, tmp)
        need(
            inventory(root) == json.loads((HERE / "digests.json").read_text()),
            "inventory",
        )
        if not a.rows_only:
            geometry(root)
        if not a.geometry_only:
            rows(root, tmp, SECTORS if a.sector is None else (a.sector,))
    print(
        "PASS",
        "geometry" if a.geometry_only else "both row proofs",
        "all sectors" if a.sector is None else f"sector {a.sector}",
    )


if __name__ == "__main__":
    main()
