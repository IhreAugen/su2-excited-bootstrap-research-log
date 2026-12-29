"""Resolve the signed short direction in the free dimension at every (q,j) through 60.

To keep the two earlier programs intact the generator inserts only the
flux bookkeeping. The edge sweep marks x=1 -> x=0. The layer algorithm
marks the first of each ordered pair of normal links (x=0 -> x=1).
"""

from collections import Counter
from pathlib import Path
import argparse
import os
import shlex
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
D = HERE.parent


def need(ok, *why):
    if not ok:
        raise ValueError(why)


def source(name, edits):
    text = (D / "shear" / (name + ".cpp")).read_text()
    for old, new in edits:
        need(text.count(old) == 1, "source pattern", name, old)
        text = text.replace(old, new)
    return text


def edge():
    # j and q have equal parity. Store only floor(j/2), freeing bit 11.
    return source(
        "free",
        [
            (
                "std::vector<std::pair<int, int>> list;",
                "struct Link { int v,w,cross; };\n    std::vector<Link> list;",
            ),
            ("list.emplace_back(x, y);", "list.push_back({x, y, j==0 && (sign==1 ? x : y)>=9});"),
            ("auto [x, y] : list", "auto [x, y, cross] : list"),
            ("and 7..11 store q and j.", "and 7..10 store q and floor(j/2). Bit 11 is the flux."),
            ("j = (code >> 7) & 31,", "j = 2*((code >> 7) & 15)+(q & 1), flux = (code >> 11) & 1,"),
            (
                "Key(e | (s << 7) | (load << 12))",
                "Key(e | ((s/2) << 7) | ((flux ^ (cross & n)) << 11) | (load << 12))",
            ),
            ("s < 32 && load", "s < 32 && (s&1)==(e&1) && load"),
            (
                '<< (code >> 7) << " " << num',
                '<< 2*((code >> 7) & 15)+(code & 1) << " " << ((code >> 11) & 1) << " " << num',
            ),
        ],
    )


def layers():
    return source(
        "layers",
        [
            ("int q, n;\n    explicit", "int q, n, flux;\n    explicit"),
            ("n(key >> 44)", "n((key >> 44) & 31), flux((key >> 49)&1)"),
            (
                "return word | (U(q) << 36) | (U(n) << 44);",
                'if(n>=32) throw std::runtime_error("n"); return word | (U(q) << 36) | (U(n) << 44) | (U(flux)<<49);',
            ),
            ("y.n += m + n;", "y.n += m + n;\n                    y.flux ^= m&1;"),
            ("x.n + h.n, x.q + h.q", "x.n + h.n + 32*x.flux, x.q + h.q"),
            ('g.first << " " << c', '(g.first%32) << " " << (g.first/32) << " " << c'),
        ],
    )


def audit(rows):
    total = Counter()
    low = Counter()
    for (q, j, s), n in rows.items():
        need(0 <= 3 * j <= q <= 60 and (q - j) % 2 == 0 and s in (0, 1) and n > 0, "state")
        total[q, j] += n
        if q <= 36 and q:
            low[q, j, s] += n
    ref = {}
    for row in (D / "shear/free.txt").read_text().splitlines():
        q, j, n = map(int, row.split())
        need((q, j) not in ref, "old census")
        ref[q, j] = n
    need(total == ref, "sum over flux")
    expected = Counter()
    for row in (D / "filters/census.txt").read_text().splitlines():
        c, q, j, _, n = map(int, row.split())
        expected[q, j, c % 2] += n
    need(low == expected, "orbit ranks")
    print("rows q,j", len(total), "q,j,flux", len(rows), "low", len(low), flush=True)


def parse(text):
    d = {}
    for row in text.splitlines():
        q, j, s, m = map(int, row.split())
        need((q, j, s) not in d, "repeated rank")
        d[q, j, s] = m
    audit(d)
    return d


def counts():
    return parse((HERE / "flux60.txt").read_text())


def rebuild(folder):
    results = []
    for name, generate, args in [
        ("edge", edge, [("60", "0"), ("60", "1")]),
        ("layers", layers, [()]),
    ]:
        code = folder / (name + ".cpp")
        code.write_text(generate())
        tool = folder / name
        subprocess.run(
            [*shlex.split(os.environ.get("CXX", "c++")), "-O3", "-std=c++17", code, "-o", tool],
            check=True,
        )
        for run in args:
            print(name, *run, flush=True)
            out = subprocess.run([tool, *run], text=True, capture_output=True, check=True)
            results.append(parse(out.stdout))
    need(results[0] == results[1] == results[2], "edge vs layer")
    return results[0]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", type=Path)
    args = p.parse_args()
    with TemporaryDirectory() as folder:
        result = rebuild(Path(folder))
    if args.write:
        with args.write.open("x") as f:
            for (q, j, s), n in sorted(result.items()):
                print(q, j, s, n, file=f)
    else:
        need(result == counts(), "archive")
    for q in range(27, 61):
        pos, neg = [sum(n for (e, j, b), n in result.items() if q == e and s == b) for s in [0, 1]]
        if pos + neg:
            print(q, pos, neg)
