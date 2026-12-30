"""Regenerate q<=28, verify it first, then try five one-unit changes."""

from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess, os, shlex

from generate import generate
from inputs import prepare, HERE


def main(directory):
    raw = directory / "mini"
    generate(raw, 28)
    table = directory / "local.txt"
    prepare(table)
    exe = directory / "test"
    subprocess.run(
        [
            *shlex.split(os.environ.get("CXX", "c++")),
            "-std=c++17",
            "-O3",
            HERE / "audit.cpp",
            "-o",
            exe,
        ],
        check=True,
    )
    command = [exe, table, "28", "0"]
    subprocess.run(command, cwd=raw, check=True)
    with (raw / "graph.txt").open() as f:
        n, N, *_ = map(int, next(f).split())
    for name, r, c, fail in [
        ("graph.txt", 1, 1, "orbit coverage"),
        ("graph.txt", n + 1, 2, "sector"),
        ("graph.txt", N + 1, 2, "bond mismatch"),
        ("pc.txt", 0, 3, "corner mismatch"),
        ("census.txt", 0, 4, "census equality"),
    ]:
        target = raw / name
        data = target.read_bytes()
        rows = data.splitlines()
        parts = rows[r].split()
        parts[c] = str(1 + int(parts[c])).encode()
        rows[r] = b" ".join(parts)
        target.write_bytes(b"\n".join(rows) + b"\n")
        p = subprocess.run(command, cwd=raw, text=True, capture_output=True)
        target.write_bytes(data)
        if p.returncode != 2 or p.stderr.strip() != fail:
            raise ValueError(name, r, c, p)
        print("rejected", name, r, c, fail)


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        main(Path(tmp))
