"""Independent rational pressure check at r=29/20 for both nodal pieces."""
from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"pressure"))
from audit import independent, exact_ldl
from quadratic_audit import independent_residual


def repeat():
    basis, entries = independent()
    size = len(basis)
    G, K, V, S = ([[entries[max(i, j), min(i, j)][m] for j in range(size)]
                   for i in range(size)] for m in range(4))
    R = independent_residual(G, V, S)
    print("orbit dimension", size, "moments", 4*len(entries), "residual", size*size)
    t, P = Q(29, 20), Q(28704, 100000)
    tail = Q(19, 2) + 6*(P-t)
    if tail <= 0:
        raise ArithmeticError("tail")
    print("coupling", t, "pressure cap", P, "tail", tail)
    # No row normalization: multiply the Schur form by the positive 4*tail.
    A = [[tail*(K[i][j]+24*P*G[i][j]-2*t*V[i][j])-t*t*R[i][j]
          for j in range(size)] for i in range(size)]
    exact_ldl(A)


if __name__ == "__main__":
    repeat()
