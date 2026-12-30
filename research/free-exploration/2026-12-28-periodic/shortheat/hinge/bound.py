"""Compression of the neutral two-period box orthogonal to both 1 and W1."""

from square import wave, adjacency, prepare, require, Path, sys
from weights import selected, readpairs, proposal, check, Q

HERE = Path(__file__).resolve().parent
CUT = Q("1.26862")
RHO = 724


def pairing(raw, work, case):
    from flint import fmpz_mat

    p, edges, inc, rev = wave(raw)
    n, N, m, q, ids = selected(work, 0, 0)
    x = {}
    y = {}
    for i, (a, b) in zip(ids, readpairs(case / "weights.gz"), strict=True):
        if i == p or i in inc:
            x[i], y[i] = a, b
    W = adjacency(p, edges, x, y)
    d = sum(W[0])
    for k in (RHO, 722):
        # Clear 2*10^6 in L - (1-rho^2) D, then restrict to the true hyperplane.
        M = [
            [(2 * k * k - 10**6) * d * int(i == j) - 10**6 * W[i][j] for j in range(24)]
            for i in range(24)
        ]
        T = fmpz_mat(
            [
                [M[i][j] + M[-1][-1] - M[i][-1] - M[-1][j] for j in range(23)]
                for i in range(23)
            ]
        )
        poly = (-T).charpoly()
        bad = sum(r <= 0 for r in poly.coeffs())
        print("pair cost", k, "nonpositive", bad, "of", len(poly.coeffs()), flush=True)
        require((not bad) == (k == RHO), "restricted form")


def main():
    mode = sys.argv[1]
    raw, base, work = map(Path, sys.argv[2:5])
    case = Path(sys.argv[5]) if len(sys.argv) > 5 else HERE / "cert"
    if mode == "propose":
        proposal(work, 0, 0, CUT, case)
    elif mode == "prepare":
        prepare(raw, base, work, RHO)
    elif mode == "check":
        pairing(raw, work, case)
        check(work, 0, 0, CUT, case)
    else:
        raise ValueError(mode)


if __name__ == "__main__":
    main()
