"""Independently expand local monomials and compare full heat rows before and after straightening."""

from generate import HERE, PAIR, build
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import subprocess
import sys

sys.path[:0] = [str(PAIR), str(HERE.parent / "longer")]
from shift import need, archive, frozen  # noqa: E402
from coefficient import content  # noqa: E402


def run(root, sanitize, complete):
    check = subprocess.check_output([build(root, "check", sanitize)])
    print(check.decode(), end="", flush=True)
    for name in ("endpoint", "coordinate", "forward"):
        if name == "forward":
            feed = content("feed14.txt.gz")
            answer = content("pressure14.txt.gz")
            ids = range(0, len(feed.splitlines()), 301) if complete else [0, 301, 22274]
            args = []
        else:
            answer = archive(6)
            size = len(answer.splitlines())
            feed = b"".join(frozen("feed.in").splitlines(keepends=True)[:size])
            ids = range(size) if complete else [0, 1, 2, 17, 59, 429, 1902, 2949, size - 1]
            args = ["6"]
        src = feed.splitlines(keepends=True)
        dst = answer.splitlines(keepends=True)
        need(len(src) == len(dst), "word count")
        tool = build(root, name, sanitize)
        got = subprocess.check_output([tool, *args], input=b"".join(src[i] for i in ids))
        need(got == b"".join(dst[i] for i in ids), (name, "match"))
        bad = [b"0 0 2 1 1 3 4 1 2 3 4\n", b"0 0 2 1 2 3 4 1 2 3 5\n", b"0 0 2 1 2 3 4\n"]
        for raw in bad:
            r = subprocess.run([tool, *args], input=raw, capture_output=True)
            need(
                r.returncode == 2 and not r.stdout and r.stderr.strip() in (b"link", b"input parity"),
                "negative",
            )
        print(name, len(ids), "rejected", len(bad), "sanitized", sanitize, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--full", action="store_true")
    p.add_argument("--sanitize", action="store_true")
    a = p.parse_args()
    with TemporaryDirectory() as tmp:
        run(Path(tmp), False, a.full)
        if a.sanitize:
            run(Path(tmp), True, False)
