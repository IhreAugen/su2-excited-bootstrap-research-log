"""A second charge enumeration, 14-node contraction and auxiliary vacuum audit."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from cross_phase import ctx, arb, charge, charges, orbit, trace, check, audits, spectrum
from cross_sector_heat import recover


def main(points=None, slope=127, height=107710, folder=HERE, *, emit=False):
    ctx.prec = 192
    audits()
    counts = spectrum()
    material = [recover("A", j, 8)[0] for j in range(3)]
    if points is None:
        points = [(50, 204, 195), (55, 208, 155), (60, 213, 129), (70, 222, 103)]
    for k, x, cap in points:
        y = 1000 * x - slope * (10 * k - x)
        t, z, u = arb(x) / 100, arb(y) / 100000, arb(k) / 10
        out = {}
        lines = []
        for a, v in sorted(charges().items()):
            p, b, c = charge(a, v, t, z, include_two=True)
            lines.append(" ".join(map(str, (*a, len(v), p, b, c))))
            for key in orbit(a):
                check(key not in out, "overlap")
                out[key] = ((52 * p + 29 * c + 80) // 81, (123 * b + 199) // 200)
        file = folder / f"case{k}.txt"
        text = "\n".join(lines) + "\n"
        if emit:
            with file.open("x") as f:
                f.write(text)
        else:
            check(text == file.read_text(), "charges", k)
        cost = 54 * arb(height) / 1000000
        a = trace(out, t, u, cost, counts, cap + 10)
        shift = cost * (u - t) - arb(447) * u / 100

        def f(M):
            return sum(arb(c) * (z / t) ** (i + j) for (i, j), c in M.items())

        values = []
        for _, N, H, W in material:
            v = (z * f(W) - t * f(H)) / f(N)
            result = a.exp() - (shift + v).exp()
            check(result < cap, "subtraction", k)
            values.append(result.str(12))
        print("times ten", k, "with auxiliary vacuum removed", *values, flush=True)
    print("PASS 14 nodes and independent vacuum contractions")


if __name__ == "__main__":
    main()
