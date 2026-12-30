"""Raw graph identifiers. Hash the decompressed contents, independent of gzip."""

import gzip
from pathlib import Path
import json
import hashlib
import sys

HERE = Path(__file__).resolve().parent


def digest(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def inventory(root):
    return {
        k: digest(root / k)
        for k in ("census.txt", "graph.txt.gz", "corners.gz", "pc.txt")
    }


def verify(root):
    ref = json.loads((HERE / "digests.json").read_text())
    if inventory(root) != ref:
        raise ArithmeticError("C68 raw tapes")
    return {k: v for k, v in ref.items() if k != "pc.txt"}


if __name__ == "__main__":
    print(json.dumps(inventory(Path(sys.argv[1])), indent=2))
