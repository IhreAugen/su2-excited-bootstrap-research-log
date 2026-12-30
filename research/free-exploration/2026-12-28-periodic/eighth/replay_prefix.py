"""Replay the eighth column through total degree 15 and the signed geometry through 17."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys

import extra_low
from prefix8 import HERE, DATA, unpack16, feeds, expand, check_maps, need, read


def run(script, *args):
    subprocess.run([sys.executable, "-B", HERE / (script + ".py"), *args], check=True)


def layout(folder, full=False):
    """Obtain both raw degree-16 word lists, optionally recomputing all groups and orbits."""
    import rectangular, cubic, lower

    first = folder / "generated"
    second = folder / "cube3"
    if full:
        rectangular.generate(first)
        cubic.generate(second, first)
        a, b, c = feeds()
        path = folder / "through14"
        path.write_bytes(a + b)
        last = folder / "fifteen"
        last.write_bytes(c)
        recovered = folder / "low-maps"
        lower.generate(second, path, last, recovered)
        for name in ("match.csv", "extra.in", "feed.in", "weights.csv"):
            need((recovered / name).read_bytes() == read(name), name)
    for label, path in [("short", first), ("cube", second)]:
        p = path / "16"
        files = ["reps", "weights.csv", "feed.in"]
        if label == "cube":
            files += ["match.csv", "extra.in"]
        if not full:
            p.mkdir(parents=True)
        for f in files:
            raw = unpack16(label + "-" + f)
            if full:
                need((p / f).read_bytes() == raw, "geometry", label, f)
            else:
                with (p / f).open("xb") as out:
                    out.write(raw)
        if full:
            # The generators also emit degree 17. Winding multiplicities for
            # that degree use the archive, so bind it to the fresh enumeration.
            from check17 import source

            for f in files:
                need(
                    (path / "17" / f).read_bytes() == source(label + "-" + f),
                    "degree 17 geometry",
                    label,
                    f,
                )
            print("PASS fresh geometry 16 and 17", label, len(files), "files each", flush=True)


def lower_degree():
    """Check the A energy layers and the B zero-time logarithm with old data."""
    from fractions import Fraction
    from collections import defaultdict
    from csv import DictReader

    old = (HERE.parent / "tiers/moments.txt").read_bytes()
    rows = (DATA / "A15.txt").read_bytes().splitlines(keepends=True)
    subset = [r for r in rows if int(r.split()[1]) <= 7]
    need(b"".join(subset) == old, "A layers")
    changes = (DATA / "changes15.txt").read_text().splitlines()
    prev = (HERE.parent / "twist/changes.txt").read_text().splitlines()
    need(
        [r for r in changes if int(r.split()[2]) <= 7] == [r for r in prev if r.split()[1] != "0"],
        "A change layers",
    )
    terminal = defaultdict(Fraction)
    for r in changes:
        k, i, j, q, c = r.split()
        if int(i) + int(j) == 15:
            need((i, j) == ("7", "8"), "last derivative")
            terminal[k] += int(q) * Fraction(c) / 4
    legacy = {
        r.split()[0]: Fraction(r.split()[4]) for r in prev if r.split()[1:4] == ["0", "15", "0"]
    }
    need({k: v for k, v in terminal.items() if v} == legacy, "A terminal pressure")
    print("PASS previous signed layers and terminal", len(prev), flush=True)
    sums = defaultdict(Fraction)
    for row in (DATA / "B15.txt").read_text().splitlines():
        i, j, q, c = row.split()
        sums[int(i), int(j)] += Fraction(c)
    energies = {
        int(d): Fraction(x)
        for d, x in map(str.split, (DATA / "B15.energy").read_text().splitlines())
    }
    seen = set()
    with (HERE.parent / "fullgram/gram.csv").open() as f:
        for row in DictReader(f):
            if row["L"] != "3":
                continue
            i, j = int(row["left"]), int(row["right"])
            if j > 8:
                continue
            need((i, j) not in seen and i <= j and i + j <= 14, "B table")
            seen.add((i, j))
            need(
                sums[i, j] == Fraction(row["log_overlap"])
                and energies.get(i + j, 0) == Fraction(row["total_pressure_at_sum"]),
                "B",
                i,
                j,
            )
    need(seen == {(i, j) for j in range(9) for i in range(j + 1) if i + j <= 14}, "B coverage")
    print("PASS previous A layers and B log/pressure", len(subset), len(seen), flush=True)


def verify(folder, flags):
    lower_degree()
    extra_low.check(*(read(t) for t in ("extra.in", "direct", "heat")))
    check_maps()
    if flags.full or flags.signs:
        layout(folder, flags.full)
        run("winding8", folder, "--cross")
        print("PASS both charge counts, all translations", flush=True)
    if flags.solve_low:
        import solver

        tool = solver.build(folder)
        for mode, archive in [("pressure", "direct"), ("8", "heat")]:
            output = subprocess.check_output([tool, mode], input=read("extra.in"))
            need(output == read(archive), "cubic", mode)
            print("PASS cubic extra", mode, flush=True)
    if flags.coordinates:
        import solver

        tool = solver.build(folder, coordinates=True, validate=True)
        output = subprocess.check_output([tool, "8"], input=read("extra.in"))
        need(output == read("heat"), "coordinate contraction")
        print("PASS cubic coordinate contraction", flush=True)
    if flags.prefix or flags.solve_a:
        expand(folder)
        if flags.solve_a:
            import solver

            tool = solver.build(folder)
            for d, part in zip([13, 14, 15], feeds(), strict=True):
                output = subprocess.check_output([tool, "8"], input=part)
                need(output == (folder / f"eight{d}.out").read_bytes(), "short heat", d)
                print("PASS short degree group", d, flush=True)
        result = folder / "recovered"
        run("assemble8", folder, result, "15")
        for p in ("A15.txt", "A15.energy", "B15.txt", "B15.energy"):
            need((result / p).read_bytes() == (DATA / p).read_bytes(), "sums", p)
        for degree in ["15", "17"]:
            run("extra8", folder, degree)
        print("PASS unsigned and signed extensions", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for mode in ("prefix", "solve-low", "solve-a", "coordinates", "signs", "full"):
        parser.add_argument("--" + mode, action="store_true")
    with TemporaryDirectory() as work:
        verify(Path(work), parser.parse_args())
