"""Join the archived extension to the degree-eleven short-box calculation."""

from pathlib import Path
from io import StringIO
import gzip
import sys

HERE = Path(__file__).resolve().parent
SHORT = HERE.parent / "slab"
sys.path.insert(0, str(SHORT))


def frozen(name):
    low, extra = {
        "reps": ("orbits.txt.gz", "orbits.txt.gz"),
        "feed.in": ("feed.txt.gz", "feed.txt.gz"),
        "weights.csv": ("weights.csv", "extra.csv"),
        "connected": ("eleven.txt.gz", "connected.txt.gz"),
    }[name]

    def read(p):
        raw = p.read_bytes()
        return gzip.decompress(raw) if p.suffix == ".gz" else raw

    return read(SHORT / low) + read(HERE / extra)


def streams():
    return [StringIO(frozen(k).decode("ascii")) for k in ("weights.csv", "connected")]


def small():
    from sumgrams import series

    return series(*streams(), 13)
