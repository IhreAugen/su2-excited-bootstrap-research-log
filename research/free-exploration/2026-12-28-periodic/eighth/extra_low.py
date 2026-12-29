"""Compare direct and two heat evaluations for the 460 additional cubic words."""

from fractions import Fraction
from collections import Counter
from pathlib import Path
from hashlib import sha256
import sys, gzip

HERE = Path(__file__).resolve().parent


def need(x, *why):
    if not x:
        raise ValueError(why)


def check(inputs, direct, heat):
    counts = Counter()
    terms = 0
    columns = 0
    for k, (word, p, r) in enumerate(
        zip(inputs.splitlines(), direct.splitlines(), heat.splitlines(), strict=True)
    ):
        idx, zero, n, *edges = map(int, word.split())
        need(idx == k and not zero and 2 <= n <= 15 and len(edges) == 4 * n, "word", k)
        mult = Counter(map(abs, edges))
        need(min(mult) > 0 and not any(t % 2 for t in mult.values()), "parity")
        name, x = p.split()
        target = 4 * Fraction(x.decode())
        key, *fields = r.split()
        need(key == name == str(k).encode(), "record")
        values = {j: Fraction(0) for j in range(max(1, n - 8), n // 2 + 1)}
        prev = (0, 0)
        for field in fields:
            i, q, frac = field.split(b":")
            i, q = int(i), int(q)
            coeff = Fraction(frac.decode())
            need(i in values and 0 < q <= 4 * i * (i + 2) and coeff and (i, q) > prev, "entry", k)
            prev = i, q
            values[i] += q * coeff
            terms += 1
        need(values and set(values.values()) == {target}, "direct", k)
        counts[n] += 1
        columns += len(values)
    need(counts, "empty")
    print("n words", *sorted(counts.items()))
    print("total columns terms", sum(counts.values()), columns, terms)
    print(
        "SHA256 feed direct heat",
        *(sha256(x).hexdigest() for x in (inputs, direct, heat)),
        sep="\n",
    )


def read(name):
    return gzip.decompress((HERE / "sixteen" / ("low-" + name + ".gz")).read_bytes())


if __name__ == "__main__":
    if len(sys.argv) > 1:
        work = Path(sys.argv[1])
        raw = (work / "low460").read_bytes()
        need((work / "alt460").read_bytes() == raw, "alternate")
        check((work / "lower" / "extra.in").read_bytes(), Path(sys.argv[2]).read_bytes(), raw)
    else:
        check(*(read(name) for name in ("extra.in", "direct", "heat")))
