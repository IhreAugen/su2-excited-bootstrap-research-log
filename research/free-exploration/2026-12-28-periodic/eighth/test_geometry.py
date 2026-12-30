"""Isolate the file comparisons used by replay_prefix.py --full.

Feed temporary fixtures in place of geometry generators, then alter exactly
one byte without changing a file length. This tests rejection only. Use the
separate --full run to regenerate the geometry.
"""

from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import check17
import cubic
import lower
import rectangular
import replay_prefix


def trial(bad=None):
    def fixtures(root, *args):
        label = {"generated": "short", "cube3": "cube"}[root.name]
        files = ["reps", "feed.in", "weights.csv"]
        if label == "cube":
            files += ["extra.in", "match.csv"]
        for degree, source in [(16, replay_prefix.unpack16), (17, check17.source)]:
            folder = root / str(degree)
            folder.mkdir(parents=True)
            for name in files:
                data = source(label + "-" + name)
                if bad == (label, degree, name):
                    data = bytes([data[0] ^ 1]) + data[1:]
                (folder / name).write_bytes(data)

    def low_fixture(cube, first, second, out):
        out.mkdir()
        for name in ["match.csv", "extra.in", "feed.in", "weights.csv"]:
            (out / name).write_bytes(replay_prefix.read(name))

    with (
        TemporaryDirectory() as tmp,
        patch.object(rectangular, "generate", fixtures),
        patch.object(cubic, "generate", fixtures),
        patch.object(lower, "generate", low_fixture),
    ):
        try:
            replay_prefix.layout(Path(tmp), full=True)
        except ValueError as exc:
            if bad is not None:
                label, degree, name = bad
                error = "geometry" if degree == 16 else "degree 17 geometry"
                if exc.args == ((error, label, name),):
                    print("PASS rejected", label, degree, name)
                    return
            raise
        if bad is not None:
            raise ArithmeticError(("alteration accepted", bad))
        print("PASS unmodified fixtures")


if __name__ == "__main__":
    print("Fixture test only. The layout comparison runs without fresh enumeration.", flush=True)
    trial()
    trial(("short", 17, "feed.in"))
    trial(("cube", 17, "match.csv"))
    trial(("short", 16, "weights.csv"))
    trial(("cube", 16, "extra.in"))
