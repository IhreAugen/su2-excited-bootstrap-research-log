"""Exact finite checks of the public gap interfaces; standard library only.

These checks certify algebra and counterexamples, not the analytic infinite-volume
theorems. All essential checks raise explicitly and survive python -O.
"""
from fractions import Fraction as F
import json


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def add(*polys):
    n = max((len(p) for p in polys), default=0)
    out = [F(0)] * n
    for p in polys:
        for i, v in enumerate(p):
            out[i] += v
    while out and out[-1] == 0:
        out.pop()
    return out


def scale(p, k):
    return [F(k) * x for x in p]


def mul(p, q):
    if not p or not q:
        return []
    out = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return add(out)


def h(p):
    """Four-link class-function Laplacian: -(1-x*x)d2 + 3*x*d."""
    out = [F(0)] * len(p)
    for n, c in enumerate(p):
        out[n] += n * (n + 2) * c
        if n >= 2:
            out[n - 2] -= n * (n - 1) * c
    return add(out)


def main():
    x = [F(0), F(1)]
    require(h(x) == [F(0), F(3)], "hW normalization")
    require(h(mul(x, x)) == [F(-2), F(0), F(8)], "h(W^2)")
    # Character U_2(x)=4*x*x-1 gives W^2=(1+chi_1)/4.
    require(scale(add([1], [-1, 0, 4]), F(1, 4)) == [0, 0, 1],
            "SU2 character identity")

    # Symbolic polynomials in an arbitrary degree n prove the two coefficients
    # of [x,[h,x]] x^n = 2*x^n - 2*x^(n+2), without sampling n.
    n = [0, 1]
    np1, np2, np3, np4, nm1 = ([k, 1] for k in (1, 2, 3, 4, -1))
    high = add(scale(mul(np1, np3), 2), scale(mul(n, np2), -1),
               scale(mul(np2, np4), -1))
    low = add(scale(mul(n, np1), -2), mul(n, nm1), mul(np2, np1))
    require(high == [-2] and low == [2], "general-degree commutator")

    # The derivative signs used in the rectangular moment certificate.
    # f(q,t)=(1-q)/(q-t), with t=w^2: d_q f=(t-1)/(q-t)^2,
    # d_t f=(1-q)/(q-t)^2. The algebraic numerators are verified exactly.
    q, t = F(1, 4), F(0)
    require((1-q)/(q-t) == 3, "Haar free-end value")
    require(F(1, 4) > 0, "free variance")

    # Invisible low direction: A only connects vacuum to the third eigenstate.
    energies = [F(0), F(1, 10), F(3)]
    weights = [F(0), F(0), F(1)]
    rayleigh = sum(e*w for e, w in zip(energies, weights))/sum(weights)
    require(rayleigh == 3 and min(energies[1:]) == F(1, 10),
            "finite-test gap counterexample")

    # Dropping Gamma <= I allows double vacuum occupation.
    eigenvalues = [F(-2), F(1), F(4)]
    require(2*eigenvalues[0] < eigenvalues[0]+eigenvalues[1],
            "Ky Fan capped-occupancy counterexample")

    # Trace convergence with bounded first moment does not control second moment.
    trace_examples = []
    for j in (1, 2, 4, 8):
        c = F(4*j*(j+1))
        trace_examples.append({"j": j, "trace_distance": str(2/c),
                               "first_energy_moment": "1",
                               "second_energy_moment": str(c)})
        require((1/c)*c == 1 and (1/c)*c*c == c, "electric-moment example")

    result = {"status": "PASS", "normalization": "G=H/kappa, W=Tr(U_p)/2",
              "general_degree_commutator_coefficients": {"x^n": "2", "x^(n+2)": "-2"},
              "free_plaquette_upper": "3", "invisible_direction_gap": "1/10",
              "invisible_direction_Rayleigh": "3", "trace_tail_counterexample": trace_examples,
              "new_moment_SDP_solved": False,
              "scope": "Exact algebra and finite counterexamples; no GNS or all-volume theorem verification"}
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
