"""One entry for exact checks and optional independent reconstruction, search and upstream runs."""

from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import subprocess
import sys
import os
import shlex
import csv
from charges import frozen, archive, require

HERE = Path(__file__).resolve().parent


def run(name, *args):
    return subprocess.check_output([sys.executable, "-BO", HERE / (name + ".py"), *args])


def record(name, *args):
    val = run(name, *args)
    ref = "charges_check" if name == "charges" else name
    require(val == (HERE / (ref + ".txt")).read_bytes(), name)
    print("PASS", name, flush=True)
    return [v.split() for v in val.decode().splitlines()]


def regroup(tmp):
    prefix = (HERE.parent / "eighth" / "encode.cpp").read_text().split("int main(")
    require(len(prefix) == 2, "source")
    src = tmp / "displaced.cpp"
    src.write_text(prefix[0] + (HERE / "stacks.cpp").read_text())
    tool = tmp / "displaced"
    subprocess.run(
        [
            *shlex.split(os.environ.get("CXX", "c++")),
            "-O2",
            "-std=c++17",
            "-Wall",
            "-Wextra",
            src,
            "-o",
            tool,
        ],
        check=True,
    )
    data = frozen("reps") + archive("orbits14.txt.gz") + archive("orbits15.txt.gz")
    output = tmp / "displaced.txt"
    with output.open("xb") as f:
        subprocess.run([tool], input=data, stdout=f, check=True)
    record("charges", "--reference", output)


def main(opts):
    with TemporaryDirectory() as name:
        tmp = Path(name)
        if opts.groups:
            regroup(tmp)
        else:
            record("charges")
        transport = record("transport")[1:]
        rows = record("physical")[1:]
        record("controls")
        if opts.design:
            new = tmp / "paths.json"
            record("plan", new)
            require(new.read_bytes() == (HERE / "paths.json").read_bytes(), "plan")
            with (HERE / "table.csv").open() as f:
                ends = [v["R"] for v in csv.DictReader(f)]
            require(
                run("physical", "--design", *ends) == (HERE / "table.csv").read_bytes(), "parameters"
            )
            print("PASS regenerated routes and table", flush=True)
        if opts.alternate:
            tests = record("independent")
            lengths = tests[1 : 1 + len(transport)]
            require(
                [(x[0], int(x[-2]) - 3) for x in transport] == [(s, int(n)) for s, n in lengths],
                "volumes",
            )
            alternate = tests[2 + len(transport) :]
            for a, b in zip(rows, alternate, strict=True):
                require(a[:2] + a[4:7] + a[-1:] == b[:5] + b[-1:], "bounds")
            print("PASS matched integer margins including failures", len(rows), flush=True)
    if opts.upstream:
        subprocess.run(
            [
                sys.executable,
                "-BO",
                HERE.parent / "tangent" / "replay.py",
                "--upstream",
                *(["--alternate"] if opts.alternate else []),
            ],
            check=True,
        )
        print("PASS previous certificates", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for opt in ["groups", "design", "alternate", "upstream"]:
        p.add_argument("--" + opt, action="store_true")
    main(p.parse_args())
