"""Rebuild a deterministic offline bundle or verify it in a clean directory."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

HERE = Path(__file__).resolve().parent
SPEC = json.loads((HERE / "inputs.json").read_text(encoding="utf-8"))
BASE = Path("research/free-exploration") / SPEC["path"]


def check(name, data):
    if hashlib.sha256(data).hexdigest() != SPEC["files"][name]:
        raise ValueError("input hash mismatch: " + name)


def build(root, target):
    """Read only Git objects at the pinned revision, never a moving checkout."""
    with ZipFile(target, "x") as out:
        for name in sorted(SPEC["files"]):
            data = subprocess.check_output(
                ["git", "-C", str(root), "show", SPEC["commit"] + ":" + name]
            )
            check(name, data)
            out.writestr(ZipInfo(name), data, compress_type=ZIP_DEFLATED)


def replay(bundle, root):
    with ZipFile(bundle) as src:
        if sorted(src.namelist()) != sorted(SPEC["files"]):
            raise ValueError("unexpected archive members")
        for name in src.namelist():
            dst = root / name
            if not dst.resolve().is_relative_to(root.resolve()):
                raise ValueError("nonlocal path")
            data = src.read(name)
            check(name, data)
            dst.parent.mkdir(parents=True, exist_ok=True)
            dst.write_bytes(data)
    print("Verified", len(SPEC["files"]), "files at", SPEC["commit"], flush=True)
    for command, reference in SPEC["checks"]:
        print("Running", *command, flush=True)
        data = subprocess.check_output([sys.executable, "-BOS", *command], cwd=root / BASE)
        if reference and data != (root / BASE / reference).read_bytes():
            raise ValueError("output mismatch: " + reference)
        print(data.decode().strip(), flush=True)
    print("PASS", SPEC["paper"], "from archived finite inputs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-from", type=Path, help="Git checkout with pinned commit")
    parser.add_argument("--archive", type=Path, default=HERE / "supplement.zip")
    args = parser.parse_args()
    if args.build_from:
        build(args.build_from, args.archive)
    with tempfile.TemporaryDirectory() as tmp:
        replay(args.archive, Path(tmp))
