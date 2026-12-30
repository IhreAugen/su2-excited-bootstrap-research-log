"""Compare the short-time experiments against the saved transcripts."""

import argparse
from pathlib import Path
from subprocess import check_output
import sys

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--alternate", action="store_true", help="FLINT and Arb")
    parser.add_argument(
        "--ring", action="store_true", help="Also regenerate the ring via C++17 or Arb"
    )
    parser.add_argument(
        "--tilt", action="store_true", help="Ring, tilted traces and lower envelope"
    )
    parser.add_argument(
        "--full",
        action="store_true",
        help="Include --tilt and regenerate tilted tables on the Arb pass",
    )
    parser.add_argument(
        "--sectors",
        action="store_true",
        help="Add sector floors and heat bounds. Alternate rebuilds the original graph",
    )
    parser.add_argument(
        "--raw",
        type=Path,
        help="With --alternate --sectors, reuse a full raw graph (validated)",
    )
    parser.add_argument(
        "--cube",
        action="store_true",
        help="Add all ten cube contractions and time bounds",
    )
    parser.add_argument(
        "--phase",
        action="store_true",
        help="Add vertex rotations and the short-time comparison",
    )
    parser.add_argument(
        "--bridge", action="store_true", help="Exact-input scalar pressure tests"
    )
    parser.add_argument(
        "--barrier",
        action="store_true",
        help="Continuum barrier for the cube and endpoint moments",
    )
    args = parser.parse_args()
    if args.raw and not (args.alternate and args.sectors):
        parser.error("--raw requires --alternate --sectors")
    if args.full:
        args.tilt = True
    if args.tilt:
        args.ring = True
    names = [
        ("cross_" if args.alternate else "") + s
        for s in ("orders", "tail", "peel", "surface")
    ]
    if args.ring:
        if args.alternate:
            table = check_output(
                [sys.executable, "-BO", "ring.py", "--generate"], cwd=HERE
            )
            if table != (HERE / "charge112.txt").read_bytes():
                raise ArithmeticError("charge table")
            print("PASS regenerated charge112.txt", len(table), "bytes")
        names.append("ring" if args.alternate else "ring_exact")
    if args.tilt:
        names += [("cross_" if args.alternate else "") + x for x in ("limit", "tilt")]
    if args.sectors:
        names += (
            ["sector_direct", "cross_pairs", "cross_sector_heat"]
            if args.alternate
            else ["sector_rows", "sector_heat"]
        )
    if args.cube:
        names.append("cross_cube" if args.alternate else "cube_trace")
    if args.phase:
        names += ["cross_phase"] if args.alternate else ["forests", "phase"]
    if args.bridge:
        names.append("cross_bridge_floor" if args.alternate else "bridge_floor")
    if args.barrier:
        names.append("cross_cube_barrier" if args.alternate else "cube_barrier")
    for job in names:
        run = [sys.executable, "-BO" if args.alternate else "-BOS", job + ".py"]
        if job in ("cross_tilt", "cross_cube", "cross_phase") and args.full:
            run.append("--regenerate")
        if job == "sector_direct":
            if args.raw:
                run.extend(["--raw", str(args.raw.resolve())])
            if args.full:
                run.append("--channels")
        result = check_output(run, cwd=HERE)
        if job == "sector_direct":
            # A separate prefix logs the requested upstream rebuild and channel checks.
            start = result.index(b"PASS raw graph ")
            print(result[:start].decode(), end="")
            result = result[start:]
        if result != (HERE / (job + ".txt")).read_bytes():
            raise ArithmeticError(f"Transcript mismatch in {job}")
        print("PASS", job, len(result), "bytes")


if __name__ == "__main__":
    main()
