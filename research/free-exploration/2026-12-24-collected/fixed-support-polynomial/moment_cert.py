"""Exact rational certificates for polynomial gap upper bounds.

No SDP solver is required.  Optional scipy calls SEARCH for LP multipliers;
every returned support bound is then recomputed using Fraction arithmetic.
The physical input contract is external: the supplied moment region must
contain the true vacuum.  This module certifies implications from that region.

Polynomial coefficients are [c0,c1,...,ck].  The constant is discarded because
centering removes it.  Moments are m_0,...,m_{2k}; m_0 should be fixed to one.
"""

from __future__ import annotations

import argparse
import json
from fractions import Fraction
from typing import Any, Sequence


def rational(x: Any) -> Fraction:
    """Interpret a decimal string literally; never claim floating input exact."""
    if isinstance(x, Fraction):
        return x
    if isinstance(x, int):
        return Fraction(x)
    return Fraction(str(x))


def _dot(a: Sequence[Fraction], b: Sequence[Fraction]) -> Fraction:
    return sum((x * y for x, y in zip(a, b)), Fraction(0))


def _bounds(intervals):
    out = [(rational(lo), rational(hi)) for lo, hi in intervals]
    if any(lo > hi for lo, hi in out):
        raise ValueError("Empty moment interval")
    return out


def linear_interval(q, intervals, constant=0):
    """Exact range of an affine form on a box."""
    q = list(map(rational, q))
    intervals = _bounds(intervals)
    if len(q) != len(intervals):
        raise ValueError("Coefficient and box dimensions differ")
    lo = hi = rational(constant)
    for c, (a, b) in zip(q, intervals):
        lo += min(c * a, c * b)
        hi += max(c * a, c * b)
    return lo, hi


def polynomial_linear_forms(coefficients, dimension=None):
    """Return exact coefficient arrays for mean mu, second moment B, and N.

    mu = E[p], B = E[p^2], N = E[(1-W^2) p'(W)^2].
    Indices in returned arrays correspond directly to m_j, including j=0.
    """
    c = list(map(rational, coefficients))
    if not c:
        raise ValueError("An empty polynomial is not a probe")
    c[0] = Fraction(0)
    while len(c) > 1 and not c[-1]:
        c.pop()
    k = len(c) - 1
    if k < 1:
        raise ValueError("A constant polynomial has zero centered norm")
    n = 2 * k + 1 if dimension is None else dimension
    if n < 2 * k + 1:
        raise ValueError("Moments through degree 2k are required")
    mu = [Fraction(0)] * n
    B = [Fraction(0)] * n
    N = [Fraction(0)] * n
    for i in range(1, k + 1):
        mu[i] = c[i]
        for j in range(1, k + 1):
            B[i + j] += c[i] * c[j]
            N[i + j - 2] += i * j * c[i] * c[j]
            N[i + j] -= i * j * c[i] * c[j]
    return {"coefficients": c, "degree": k, "mean": mu,
            "second_moment": B, "dirichlet": N}


def fixed_polynomial_box_certificate(coefficients, moment_intervals, upper=None):
    """Certify a fixed-probe upper bound using only moment intervals.

    If upper is absent, returns N_hi/(B_lo - max(mu_lo^2,mu_hi^2)).
    If upper is supplied, additionally exploits a secant bound on mu^2,
    retaining all cancellations among identical moment variables.
    Failure means the input box is too wide for this certificate, not that
    the proposed upper bound or the underlying physical statement is false.
    Every non-None numeric certificate is a Fraction.
    """
    box = _bounds(moment_intervals)
    forms = polynomial_linear_forms(coefficients, len(box))
    a, b = linear_interval(forms["mean"], box)
    Blo, _ = linear_interval(forms["second_moment"], box)
    _, Nhi = linear_interval(forms["dirichlet"], box)
    vlo = Blo - max(a * a, b * b)
    result = {"degree": forms["degree"], "coefficients": forms["coefficients"],
              "mean_interval": (a, b), "second_moment_lower": Blo,
              "numerator_upper": Nhi, "variance_lower": vlo,
              "upper": None, "certified": False,
              "method": "exact rational moment box"}
    if upper is None:
        if vlo > 0 and Nhi >= 0:
            result["upper"] = Nhi / vlo
            result["certified"] = True
        return result
    U = rational(upper)
    if U < 0:
        raise ValueError("An upper gap candidate must be nonnegative")
    q = [n - U * B + U * (a + b) * m
         for n, B, m in zip(forms["dirichlet"], forms["second_moment"],
                             forms["mean"])]
    _, fhi = linear_interval(q, box, -U * a * b)
    # The same secant can improve the independent variance bound.
    vq = [B - (a + b) * m for B, m in
          zip(forms["second_moment"], forms["mean"])]
    vsec, _ = linear_interval(vq, box, a * b)
    result.update(upper=U, secant_residual_upper=fhi,
                  variance_lower=max(vlo, vsec),
                  certified=(max(vlo, vsec) > 0 and fhi <= 0),
                  method="exact rational box plus mean secant")
    return result


def exact_psd(matrix):
    """Decide positive semidefiniteness of a rational symmetric matrix.

    Exact symmetric elimination.  A zero diagonal must have a zero row;
    otherwise the corresponding 2x2 principal minor is negative.
    This checks the supplied rational matrix, not its floating ancestor.
    """
    M = [list(map(rational, row)) for row in matrix]
    n = len(M)
    if any(len(row) != n for row in M):
        raise ValueError("Matrix must be square")
    if any(M[i][j] != M[j][i] for i in range(n) for j in range(n)):
        return False
    while M:
        pivot = M[0][0]
        if pivot < 0:
            return False
        if pivot == 0:
            if any(M[0][1:]):
                return False
            M = [row[1:] for row in M[1:]]
        else:
            M = [[M[i][j] - M[i][0] * M[0][j] / pivot
                  for j in range(1, len(M))]
                 for i in range(1, len(M))]
    return True


def exact_positive_definite(matrix):
    """Exact LDL test for positive definiteness, including strict pivots."""
    M = [list(map(rational, row)) for row in matrix]
    n = len(M)
    if any(len(row) != n for row in M):
        raise ValueError("Matrix must be square")
    if any(M[i][j] != M[j][i] for i in range(n) for j in range(n)):
        return False
    while M:
        pivot = M[0][0]
        if pivot <= 0:
            return False
        M = [[M[i][j] - M[i][0] * M[0][j] / pivot
              for j in range(1, len(M))]
             for i in range(1, len(M))]
    return True


def certify_ritz_lower_box(lower, moment_intervals, degree=None):
    """Certify lambda_min(D,S) >= lower for every moment in a narrow box.

    IMPORTANT: this is a LOWER bound for the variational Ritz estimate,
    not a lower bound for the physical spectral gap.

    Interval matrix errors are bounded in operator norm by their maximal
    absolute row sum.  Exact rational PSD tests on midpoint matrices minus
    these radii certify the whole box.  A strict S check excludes covariance
    nullspaces; for a singular probe family first remove dependencies.
    """
    box = _bounds(moment_intervals)
    k = (len(box) - 1) // 2 if degree is None else int(degree)
    if k < 1 or len(box) < 2 * k + 1:
        raise ValueError("Moments through 2k are required")
    t = rational(lower)
    m = [(a + b) / 2 for a, b in box]
    eps = [(b - a) / 2 for a, b in box]
    S = [[m[i + j] - m[i] * m[j] for j in range(1, k + 1)]
         for i in range(1, k + 1)]
    D = [[i * j * (m[i + j - 2] - m[i + j])
          for j in range(1, k + 1)] for i in range(1, k + 1)]
    eS = [[eps[i + j] + abs(m[i]) * eps[j] + abs(m[j]) * eps[i]
           + eps[i] * eps[j] for j in range(1, k + 1)]
          for i in range(1, k + 1)]
    eD = [[i * j * (eps[i + j - 2] + eps[i + j])
           for j in range(1, k + 1)] for i in range(1, k + 1)]
    etaS = max(map(sum, eS))
    etaA = max(sum(eD[i][j] + abs(t) * eS[i][j] for j in range(k))
               for i in range(k))
    Slow = [[S[i][j] - (etaS if i == j else 0) for j in range(k)]
            for i in range(k)]
    Alow = [[D[i][j] - t * S[i][j] - (etaA if i == j else 0)
             for j in range(k)] for i in range(k)]
    s_ok = exact_positive_definite(Slow)
    a_ok = exact_psd(Alow)
    return {"lower": t, "degree": k, "certified": s_ok and a_ok,
            "covariance_positive_definite": s_ok,
            "shifted_dirichlet_positive_semidefinite": a_ok,
            "covariance_radius": etaS, "shifted_dirichlet_radius": etaA,
            "method": "exact rational matrix enclosure of variational Ritz value",
            "scope": "Ritz-value lower enclosure; not a physical gap lower bound"}


def _trace_product(A, B):
    return sum((rational(A[i][j]) * rational(B[j][i])
                for i in range(len(A)) for j in range(len(A))), Fraction(0))


def verify_sdp_dual(objective, intervals, *, constant=0,
                    A_ub=None, b_ub=None, y=None,
                    A_eq=None, b_eq=None, z=None,
                    lmi_blocks=None, dual_psd=None):
    """Verify a rational upper bound for an affine objective on an SDP region.

    Region: x in intervals, A_ub x <= b_ub, A_eq x = b_eq,
            F_l(x) = F_l0 + sum_i x_i F_li >= 0.
    lmi_blocks[l] is [F_l0,F_l1,...,F_ln], each an exact square matrix.
    dual_psd[l] is its proposed rational PSD multiplier Z_l.

    Any nonnegative y, arbitrary z, and exactly PSD Z give a valid bound.
    Residual stationarity errors are bounded over the supplied box, so
    approximate solver multipliers can be rounded and checked safely.
    This function does not solve an SDP and does not establish that the
    physical true vacuum is in the input region; that is the input contract.
    """
    q = list(map(rational, objective))
    box = _bounds(intervals)
    n = len(q)
    if len(box) != n:
        raise ValueError("Wrong box dimension")
    A_ub = [list(map(rational, row)) for row in (A_ub or [])]
    b_ub = list(map(rational, b_ub or []))
    A_eq = [list(map(rational, row)) for row in (A_eq or [])]
    b_eq = list(map(rational, b_eq or []))
    y = list(map(rational, y if y is not None else [0] * len(A_ub)))
    z = list(map(rational, z if z is not None else [0] * len(A_eq)))
    if not (len(A_ub) == len(b_ub) == len(y)):
        raise ValueError("Inequality dual dimensions differ")
    if not (len(A_eq) == len(b_eq) == len(z)):
        raise ValueError("Equality dual dimensions differ")
    if any(len(row) != n for row in A_ub + A_eq):
        raise ValueError("Constraint row dimensions differ")
    if any(v < 0 for v in y):
        raise ValueError("Inequality multipliers must be nonnegative")
    lmi_blocks = lmi_blocks or []
    dual_psd = dual_psd or []
    if len(lmi_blocks) != len(dual_psd):
        raise ValueError("PSD multiplier dimensions differ")
    residual = q[:]
    bound = rational(constant) + _dot(y, b_ub) + _dot(z, b_eq)
    for row, v in zip(A_ub, y):
        residual = [r - v * a for r, a in zip(residual, row)]
    for row, v in zip(A_eq, z):
        residual = [r - v * a for r, a in zip(residual, row)]
    for F, Z in zip(lmi_blocks, dual_psd):
        if len(F) != n + 1:
            raise ValueError("LMI coefficient count must equal n+1")
        if not exact_psd(Z):
            raise ValueError("Proposed rational dual matrix is not PSD")
        size = len(Z)
        if any(len(mat) != size or any(len(row) != size for row in mat)
               for mat in F):
            raise ValueError("LMI matrix sizes differ")
        if any(rational(mat[i][j]) != rational(mat[j][i])
               for mat in F for i in range(size) for j in range(size)):
            raise ValueError("LMI coefficients must be real symmetric matrices")
        bound += _trace_product(Z, F[0])
        residual = [r + _trace_product(Z, Fi)
                    for r, Fi in zip(residual, F[1:])]
    _, correction = linear_interval(residual, box)
    return {"upper": bound + correction, "raw_dual_bound": bound,
            "stationarity_residual": residual,
            "box_residual_correction": correction,
            "certified": True, "y": y, "z": z,
            "method": "exact rational SDP dual plus residual box correction"}


def linear_support_certificate(objective, intervals, *, constant=0,
                               A_ub=None, b_ub=None, A_eq=None, b_eq=None,
                               max_denominator=10**12):
    """Find LP multipliers numerically, then certify their bound exactly.

    If scipy cannot solve the LP, the zero-multiplier box bound is returned.
    A floating status 'infeasible' is never itself accepted as proof.
    """
    q = list(map(rational, objective))
    box = _bounds(intervals)
    A_ub = [list(map(rational, row)) for row in (A_ub or [])]
    b_ub = list(map(rational, b_ub or []))
    A_eq = [list(map(rational, row)) for row in (A_eq or [])]
    b_eq = list(map(rational, b_eq or []))
    y = [Fraction(0)] * len(A_ub)
    z = [Fraction(0)] * len(A_eq)
    status = "box fallback"
    try:
        from scipy.optimize import linprog
        res = linprog([-float(v) for v in q],
                      A_ub=[[float(v) for v in row] for row in A_ub] or None,
                      b_ub=list(map(float, b_ub)) or None,
                      A_eq=[[float(v) for v in row] for row in A_eq] or None,
                      b_eq=list(map(float, b_eq)) or None,
                      bounds=[(float(a), float(b)) for a, b in box],
                      method="highs")
        status = res.message
        if res.success:
            y = [rational(max(0.0, -float(v))).limit_denominator(max_denominator)
                 for v in res.ineqlin.marginals]
            z = [rational(-float(v)).limit_denominator(max_denominator)
                 for v in res.eqlin.marginals]
    except ImportError:
        status = "scipy unavailable; box fallback"
    cert = verify_sdp_dual(q, box, constant=constant, A_ub=A_ub, b_ub=b_ub,
                           y=y, A_eq=A_eq, b_eq=b_eq, z=z)
    cert["search_status"] = status
    return cert


def secant_certificate_lp(coefficients, moment_intervals, upper, *,
                           mean_splits=1, A_ub=None, b_ub=None,
                           A_eq=None, b_eq=None):
    """Certified scalar-mean branch cover using a box/polyhedral vacuum region.

    The same affine objectives can be sent to an existing vacuum SDP; pass
    its returned multipliers to verify_sdp_dual instead of this LP search.
    Each branch proves both positive variance and N-U Var <= 0.  Branches
    that a floating LP calls infeasible are retained unless a certificate
    is available; this conservative behavior cannot create a false bound.
    """
    if not isinstance(mean_splits, int) or mean_splits < 1:
        raise ValueError("mean_splits must be a positive integer")
    box = _bounds(moment_intervals)
    forms = polynomial_linear_forms(coefficients, len(box))
    U = rational(upper)
    if U < 0:
        raise ValueError("Nonnegative upper candidate required")
    baseA = [list(map(rational, row)) for row in (A_ub or [])]
    baseb = list(map(rational, b_ub or []))
    mu = forms["mean"]
    # LP duals, not numerical primal optima, determine the covering interval.
    hi_cert = linear_support_certificate(mu, box, A_ub=baseA, b_ub=baseb,
                                         A_eq=A_eq, b_eq=b_eq)
    lo_cert = linear_support_certificate([-v for v in mu], box,
                                         A_ub=baseA, b_ub=baseb,
                                         A_eq=A_eq, b_eq=b_eq)
    a0, b0 = -lo_cert["upper"], hi_cert["upper"]
    branches = []
    for j in range(mean_splits):
        a = a0 + (b0 - a0) * Fraction(j, mean_splits)
        b = a0 + (b0 - a0) * Fraction(j + 1, mean_splits)
        A = baseA + [mu, [-v for v in mu]]
        rhs = baseb + [b, -a]
        q = [N - U * B + U * (a + b) * m
             for N, B, m in zip(forms["dirichlet"],
                                 forms["second_moment"], mu)]
        cert = linear_support_certificate(q, box, constant=-U * a * b,
                                           A_ub=A, b_ub=rhs, A_eq=A_eq, b_eq=b_eq)
        # lower bound Var >= B - (a+b) mu + ab
        negv = [-B + (a + b) * m
                for B, m in zip(forms["second_moment"], mu)]
        vc = linear_support_certificate(negv, box, constant=-a * b,
                                         A_ub=A, b_ub=rhs, A_eq=A_eq, b_eq=b_eq)
        vlo = -vc["upper"]
        branches.append({"mean_interval": (a, b),
                         "residual_upper": cert["upper"],
                         "variance_lower": vlo,
                         "secant_error_max": U * (b - a)**2 / 4,
                         "residual_certificate": cert,
                         "variance_certificate": vc,
                         "certified": cert["upper"] <= 0 and vlo > 0})
    return {"upper": U, "degree": forms["degree"],
            "mean_cover": (a0, b0), "branches": branches,
            "certified": all(v["certified"] for v in branches),
            "method": "exact rational LP duals and scalar mean secant cover"}


def jsonable(obj):
    if isinstance(obj, Fraction):
        return str(obj)
    if isinstance(obj, dict):
        return {str(k): jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [jsonable(v) for v in obj]
    return obj


def self_test():
    # Haar m0=1,m1=0,m2=1/4: p=W is an exact gap-3 probe.
    haar = [(1, 1), (0, 0), (Fraction(1, 4), Fraction(1, 4))]
    c = fixed_polynomial_box_certificate([0, 1], haar)
    assert c["certified"] and c["upper"] == 3
    assert fixed_polynomial_box_certificate([77, 1], haar, upper=3)["certified"]
    assert not fixed_polynomial_box_certificate([0, 1], haar, upper=2)["certified"]
    assert exact_psd([[1, 1], [1, 1]])
    assert exact_psd([[0, 0], [0, 1]])
    assert not exact_psd([[0, 1], [1, 0]])
    assert not exact_psd([[1, 2], [2, 1]])
    assert exact_positive_definite([[2, 1], [1, 2]])
    assert not exact_positive_definite([[1, 1], [1, 1]])
    assert certify_ritz_lower_box(3, haar)["certified"]
    assert not certify_ritz_lower_box(4, haar)["certified"]
    # Scalar LMI 1-x >= 0 certifies max x <= 1 (within a loose box).
    dual = verify_sdp_dual([1], [(-2, 2)],
                           lmi_blocks=[[[[1]], [[-1]]]], dual_psd=[[[1]]])
    assert dual["upper"] == 1
    # Nonzero stationarity residual is enclosed, not silently discarded.
    dual2 = verify_sdp_dual([1], [(-2, 2)],
                            lmi_blocks=[[[[1]], [[-1]]]],
                            dual_psd=[[[Fraction(9, 10)]]])
    assert dual2["upper"] == Fraction(11, 10)
    # Inequality and equality sign conventions.
    assert verify_sdp_dual([1], [(0, 9)], A_ub=[[1]], b_ub=[2],
                            y=[1])["upper"] == 2
    assert verify_sdp_dual([1], [(0, 9)], A_eq=[[1]], b_eq=[2],
                            z=[1])["upper"] == 2
    lp = secant_certificate_lp([0, 1], haar, upper=3, mean_splits=2)
    assert lp["certified"]
    # Broad independent boxes become sharp when the linear vacuum information
    # m1=0,m2=1/4 is retained.  These are synthetic adapter checks, not a run
    # of the user's physical vacuum SDP.
    loose = [(1, 1), (Fraction(-1, 10), Fraction(1, 10)),
             (Fraction(1, 5), Fraction(3, 10))]
    corr = secant_certificate_lp([0, 1], loose, upper=3, mean_splits=2,
                                 A_eq=[[0, 1, 0], [0, 0, 1]],
                                 b_eq=[0, Fraction(1, 4)])
    assert corr["certified"]
    return {"status": "passed", "haar_upper": c["upper"],
            "correlated_adapter_check": corr["certified"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        print(json.dumps(jsonable(self_test()), indent=2))
    else:
        parser.print_help()
