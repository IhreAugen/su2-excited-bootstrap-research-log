"""Hash committed inputs only after generation. The proof run reads the
published hashes. split.py checks the partition and full.py checks the global graph."""

from pathlib import Path
import gzip
import hashlib
import json
import sys
from split import SECTORS, need

HERE = Path(__file__).resolve().parent


def digest(path):
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check_tape(path):
    ref = json.loads((HERE / "digests.json").read_text())[path.parent.name]
    need(digest(path) == ref["angles"], "polar tape")


def inventory(root):
    out = {p: digest(root / p) for p in ("graph.txt", "census.txt")}
    for s in SECTORS:
        part = root / str(s)
        out[str(s)] = {
            key: digest(part / file)
            for key, file in [
                ("raw", "graph.txt"),
                ("packed", "low.gz"),
                ("angles", "pa.txt"),
            ]
        }
    return out


if __name__ == "__main__":
    print(json.dumps(inventory(Path(sys.argv[1])), sort_keys=True, indent=2))
