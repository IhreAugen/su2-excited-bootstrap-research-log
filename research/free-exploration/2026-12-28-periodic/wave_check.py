"""Independent check via the actual Haar Laplacian on two finite graphs.

Use the archived single-link convolution engine, but no vacuum-energy tables,
geometric reductions, time intervals, overlap formulas or target values.
"""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import argparse
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "2026-12-27-independent" / "check"))
from characters import decompose, full_haar, loop, plus, times  # noqa: E402


def pressure(n, closed):
    # n lower and n upper longitudinal links. n+1 cross-links before gluing.
    cross = list(range(2 * n + 1, 3 * n + 2))
    if closed:
        cross[n] = cross[0]
    words = [(i + 1, cross[i + 1], -(n + i + 1), -cross[i]) for i in range(n)]
    faces = [{(loop(w),): Q(1, 2)} for w in words]
    links = max(cross)
    psi = {(0,) * n: {(): Q(1)}}
    energy = {}
    target = (2,) * n
    for counts in sorted(product(range(3), repeat=n), key=sum)[1:]:
        rhs = {}
        for i, num in enumerate(counts):
            if num:
                prev = counts[:i] + (num - 1,) + counts[i + 1 :]
                times(rhs, faces[i], psi[prev])
        energy[counts] = -sum((full_haar(m) * v for m, v in rhs.items()), Q())
        if counts == target:
            return -energy[counts]
        for a, ea in energy.items():
            if a != counts and ea and all(i <= j for i, j in zip(a, counts, strict=True)):
                plus(rhs, psi[tuple(j - i for i, j in zip(a, counts, strict=True))], ea)
        state = {}
        for label, column in decompose(rhs, links).items():
            h4 = sum(s * (s + 2) for s in label)
            if h4:
                plus(state, column, Q(4, h4))
            elif column != {(): -energy[counts]}:
                raise ArithmeticError((counts, column, energy[counts]))
        if sum(full_haar(m) * v for m, v in state.items()):
            raise ArithmeticError("vacuum component")
        psi[counts] = state
    raise ArithmeticError("target not visited")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("n", nargs="*", type=int, default=[3, 4])
    print("L  open  ring  ring-L*open", flush=True)
    for n in ap.parse_args().n:
        if not 3 <= n <= 10:
            raise ValueError(n)
        a = pressure(n, False)
        b = pressure(n, True)
        print(n, a, b, b - n * a, flush=True)
