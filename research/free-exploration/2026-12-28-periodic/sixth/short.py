"""Short-box Galerkin data with a lower bound for the single unused norm."""

from pathlib import Path
import sys
from functools import cache

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / j) for j in ("fifth", "longer", "overlap")]
from inputs5 import small  # noqa: E402
from coefficient import coefficient, demand  # noqa: E402
from assemble import matrices  # noqa: E402


@cache
def reduced():
    raw, gram, _, _ = small()
    demand(len(raw) == 14 and (7, 7) not in gram, "orders")
    p = raw + [coefficient(d)[0] for d in (14, 15)]
    h, w = matrices(p, gram, 7)
    N = dict(gram)
    N[7, 7] = h[7, 7] / 63
    demand(N[7, 7] > 0 and all(w[i, j] == w[j, i] for i in range(8) for j in range(8)), "last entry")
    return p, N, h, w


if __name__ == "__main__":
    p, N, h, w = reduced()
    print("H77", h[7, 7])
    print("W77", w[7, 7])
    print("lower_N77", N[7, 7])
    print("pressure 1e24 floors", *(p[i] * 10**24 // 1 for i in (14, 15)))
