#!/usr/bin/env python3
"""Exact rational certificates for the infinite SU(2) one-plaquette Jacobi operator.

H_nn = n(n+2), H_n,n+1 = -r/2, n >= 0.  Only Python's standard
library is used. Decimal is used only to choose a trial vector; every
assertion about that vector is checked again with exact Fraction arithmetic.

Public API:
  certify_spectrum(N=24, r=Fraction(1), digits=50, kmax=1)
  rational_ground_vector(N=24, r=Fraction(1), digits=70)
  certify_moments(vector, r=Fraction(1), E1_lower=..., max_order=24)
The `E1_lower` argument is a lower bound for the
*absolute first excited energy E1*, not a lower bound for E1-E0.
"""
from __future__ import annotations

from decimal import Decimal, localcontext
from fractions import Fraction
from math import isqrt
from time import perf_counter
import argparse
import json


def _q(x) -> Fraction:
    if isinstance(x, Fraction):
        return x
    # Strings and integers are exact. A supplied float means its exact binary
    # value, so use Fraction("0.1") to specify the decimal parameter exactly.
    return Fraction(x)


def _decimal(x: Fraction) -> Decimal:
    return Decimal(x.numerator) / Decimal(x.denominator)


def decimal_string(x: Fraction, digits=35) -> str:
    """Human-readable approximation; the Fraction itself is the certificate."""
    with localcontext() as ctx:
        ctx.prec = digits
        return str(_decimal(x))


def outward_decimal_interval(interval, places=35):
    """Guaranteed OUTWARD decimal strings, unlike rounded display values."""
    lo, hi = map(_q, interval)
    scale = 10**places
    low_integer = (lo.numerator*scale)//lo.denominator
    high_integer = -((-hi.numerator*scale)//hi.denominator)
    def fixed(k):
        sign = "-" if k < 0 else ""
        k = abs(k)
        if not places:
            return sign+str(k)
        return sign+str(k//scale)+"."+str(k%scale).zfill(places)
    return fixed(low_integer), fixed(high_integer)


def sturm_count(diagonal, offdiag_squared, z) -> int:
    """Number of eigenvalues STRICTLY below rational z, in exact arithmetic.

    The matrix is an irreducible real Jacobi matrix when offdiag_squared>0.
    Count sign changes in leading principal determinants, omitting zeros.
    A zero final determinant corresponds to an eigenvalue equal to z and is
    not counted. Internal zeros have opposite neighbours and are harmless.
    """
    diagonal = [_q(a) for a in diagonal]
    b2, z = _q(offdiag_squared), _q(z)
    if b2 < 0:
        raise ValueError("offdiag_squared must be nonnegative")
    if b2 == 0:
        return sum(a < z for a in diagonal)
    pprev, p = Fraction(0), Fraction(1)
    previous_sign = 1
    changes = 0
    for a in diagonal:
        pprev, p = p, (a - z) * p - b2 * pprev
        if p:
            sign = 1 if p > 0 else -1
            changes += sign != previous_sign
            previous_sign = sign
    return changes


def eigen_interval(diagonal, offdiag, index, digits=50):
    """Enclose a finite Jacobi eigenvalue using rational Sturm bisection."""
    diagonal = [_q(a) for a in diagonal]
    b = abs(_q(offdiag))
    if not 0 <= index < len(diagonal):
        raise ValueError("eigenvalue index out of range")
    # Global Gershgorin interval, enlarged to avoid endpoint equality.
    lo = min(diagonal) - 2 * b - 1
    hi = max(diagonal) + 2 * b + 1
    tol = Fraction(1, 10**digits)
    while hi - lo > tol:
        mid = (lo + hi) / 2
        if sturm_count(diagonal, b*b, mid) <= index:
            lo = mid
        else:
            hi = mid
    return lo, hi


def certify_spectrum(N=24, r=Fraction(1), digits=50, kmax=1):
    """Rigorous intervals for E_0,...,E_kmax of the INFINITE operator.

    A_N is the principal N by N Jacobi truncation.  On the omitted tail,
    C_N >= c_N I, c_N=N(N+2)-abs(r). Replacing the whole tail by c_N I
    gives a lower comparison operator whose sub-c_N eigenvalues are those
    of a finite (N+1) by (N+1) Jacobi matrix B_N, with last diagonal c_N.
    Thus lambda_k(B_N) <= E_k(H) <= lambda_k(A_N), when the relevant
    lambda_k(B_N) is below c_N.  All finite eigenvalue intervals are exact.
    """
    started = perf_counter()
    r = _q(r)
    if N < 2 or not 0 <= kmax < N:
        raise ValueError("require N>=2 and 0<=kmax<N")
    diag = [Fraction(n*(n+2)) for n in range(N)]
    c = Fraction(N*(N+2)) - abs(r)
    low_diag = diag + [c]
    finite, lower, energies = [], [], []
    for k in range(kmax + 1):
        ai = eigen_interval(diag, r/2, k, digits)
        bi = eigen_interval(low_diag, r/2, k, digits)
        if not bi[1] < c:
            raise ValueError("tail comparison threshold too low: increase N")
        finite.append(ai)
        lower.append(bi)
        energies.append((bi[0], ai[1]))
    result = {
        "N": N, "r": r, "tail_lower": c,
        "energies": energies,
        "finite_energies": finite,
        "lower_model_energies": lower,
        "energy_truncation_upper": [a[1]-b[0] for a,b in zip(finite,lower)],
        "seconds": perf_counter()-started,
    }
    if kmax >= 1:
        result["gap"] = (energies[1][0]-energies[0][1],
                         energies[1][1]-energies[0][0])
        result["finite_gap"] = (finite[1][0]-finite[0][1],
                                finite[1][1]-finite[0][0])
    return result


def rational_ground_vector(N=24, r=Fraction(1), digits=70):
    """Choose an unnormalised rational trial ground vector, with u_0=1.

    Its accuracy is NOT assumed. certify_moments recomputes the residual
    including the missing link to site N. Stable backward continued
    fractions are evaluated with Decimal, then rounded to exact rationals.
    """
    r = _q(r)
    if r == 0:
        return [Fraction(1)] + [Fraction(0)]*(N-1)
    diag = [Fraction(n*(n+2)) for n in range(N)]
    lo, hi = eigen_interval(diag, r/2, 0, digits+10)
    with localcontext() as ctx:
        ctx.prec = digits+25
        energy = _decimal((lo+hi)/2)
        t = _decimal(r/2)
        ratios = [Decimal(0)]*N
        next_ratio = Decimal(0)
        for n in range(N-1, 0, -1):
            ratios[n] = t / (Decimal(n*(n+2))-energy-t*next_ratio)
            next_ratio = ratios[n]
        values = [Decimal(1)]
        for n in range(1, N):
            values.append(values[-1]*ratios[n])
        ctx.prec = digits
        return [Fraction(str(+a)) for a in values]


def sqrt_upper(x, decimal_places=80):
    """An EXACT rational upper bound for sqrt(x), grid spacing 10^-places."""
    x = _q(x)
    if x < 0:
        raise ValueError("negative square root")
    if x == 0:
        return Fraction(0)
    scale = 10**decimal_places
    target = x.numerator * scale * scale
    k = isqrt(target // x.denominator)
    if k*k*x.denominator < target:
        k += 1
    ans = Fraction(k, scale)
    assert ans*ans >= x
    return ans


def exact_moments(vector, max_order):
    """<u,W^k u>/<u,u>, k=0..K, for ZERO-EXTENDED u and infinite W.

    An extra site is appended after every application of W. This matters:
    powers of P_N W P_N are not the same as P_N W^k P_N.
    """
    u = [_q(x) for x in vector]
    norm2 = sum((x*x for x in u), Fraction(0))
    if not norm2:
        raise ValueError("zero vector")
    state = u[:]
    moments = []
    for k in range(max_order+1):
        moments.append(sum((a*b for a,b in zip(u,state)),Fraction(0))/norm2)
        if k == max_order:
            break
        previous = state
        state = []
        for n in range(len(previous)+1):
            left = previous[n-1] if n else Fraction(0)
            right = previous[n+1] if n+1 < len(previous) else Fraction(0)
            state.append((left+right)/2)
    assert moments[0] == 1
    return moments


def certify_moments(vector, r=Fraction(1), E1_lower=None,
                    max_order=24, sqrt_digits=80):
    """Certify all moments of a rational trial vector simultaneously.

    `E1_lower` must be a proved lower bound L1 for absolute E1.
    If mu=<u,Hu>/<u,u> < L1 and rho=||(H-mu)u||/||u||, then
      sin(angle(u,Omega)) <= rho/(L1-mu),
      |m_k(Omega)-m_k(u)| <= 2 rho/(L1-mu), for every k>=0.
    W is a self-adjoint contraction. The expectation estimate follows from
    the trace distance of two pure states; it does not grow with k.
    """
    if E1_lower is None:
        raise ValueError("supply a certified lower bound for absolute E1")
    u = [_q(x) for x in vector]
    r, L1 = _q(r), _q(E1_lower)
    N = len(u)
    norm2 = sum((x*x for x in u), Fraction(0))
    if norm2 <= 0:
        raise ValueError("zero vector")
    hu = []
    for n in range(N):
        val = Fraction(n*(n+2))*u[n]
        if n:
            val -= r*u[n-1]/2
        if n+1 < N:
            val -= r*u[n+1]/2
        hu.append(val)
    mu = sum((a*b for a,b in zip(u,hu)),Fraction(0))/norm2
    separation = L1-mu
    if separation <= 0:
        raise ValueError("trial Rayleigh energy is not below certified E1")
    residual2 = (sum(((a-mu*b)**2 for a,b in zip(hu,u)),Fraction(0))
                 +(r*u[-1]/2)**2)/norm2
    residual_upper = sqrt_upper(residual2, sqrt_digits)
    angle_upper = min(Fraction(1), residual_upper/separation)
    return {
        "moments": exact_moments(u, max_order),
        "radius": min(Fraction(2), 2*angle_upper),
        "rayleigh": mu,
        "residual_squared": residual2,
        "residual_upper": residual_upper,
        "sin_angle_upper": angle_upper,
        "norm_squared": norm2,
        "E1_lower": L1,
        "separation": separation,
    }


def _jsonable(obj):
    if isinstance(obj, Fraction):
        return {"numerator": str(obj.numerator), "denominator": str(obj.denominator),
                "decimal": decimal_string(obj, 45)}
    if isinstance(obj, dict):
        return {k:_jsonable(v) for k,v in obj.items()}
    if isinstance(obj,(list,tuple)):
        return [_jsonable(v) for v in obj]
    return obj


def _self_check():
    # An internal zero in a Sturm sequence and a zero final determinant.
    assert sturm_count([0,0],Fraction(1),Fraction(0)) == 1
    assert sturm_count([0,0],Fraction(1),Fraction(1)) == 1
    assert sturm_count([0,0],Fraction(1),Fraction(-1)) == 0
    # Haar m2=1/4 but m4=1/8: exercises boundary extension, not W_1 powers.
    assert exact_moments([Fraction(1)],4) == [1,0,Fraction(1,4),0,Fraction(1,8)]
    free = certify_spectrum(N=4,r=Fraction(0),digits=12)
    assert free["gap"][0] <= 3 <= free["gap"][1]
    cert = certify_spectrum(N=8,digits=30)
    lo,hi = cert["gap"]
    assert Fraction("3.11386381150635") < lo < hi < Fraction("3.11386381150637")
    vec = rational_ground_vector(8,digits=40)
    moments = certify_moments(vec,E1_lower=cert["energies"][1][0],max_order=6)
    assert 0 < moments["radius"] < Fraction(1,10**10)
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--N",type=int,default=24)
    parser.add_argument("--r",default="1",help="exact rational parameter, e.g. 1/2")
    parser.add_argument("--digits",type=int,default=50)
    parser.add_argument("--vector-digits",type=int,default=70)
    parser.add_argument("--moments",type=int,default=12)
    parser.add_argument("--output",help="optional JSON path with exact rational endpoints")
    parser.add_argument("--self-check",action="store_true")
    args = parser.parse_args()
    if args.self_check:
        _self_check()
        print("Exact-arithmetic self-checks passed.")
    spec = certify_spectrum(args.N,Fraction(args.r),args.digits)
    vec = rational_ground_vector(args.N,Fraction(args.r),args.vector_digits)
    mom = certify_moments(vec,Fraction(args.r),spec["energies"][1][0],args.moments,
                          sqrt_digits=max(80,args.vector_digits+10))
    for k,(lo,hi) in enumerate(spec["energies"]):
        show_lo,show_hi = outward_decimal_interval((lo,hi),45)
        print(f"E{k} interval: [{show_lo}, {show_hi}]")
        print(f"E{k} width: {decimal_string(hi-lo,8)}")
    lo,hi = spec["gap"]
    show_lo,show_hi = outward_decimal_interval((lo,hi),45)
    print(f"gap interval: [{show_lo}, {show_hi}]")
    print(f"gap width: {decimal_string(hi-lo,8)}")
    print(f"residual upper: {decimal_string(mom['residual_upper'],8)}")
    print(f"uniform moment radius: {decimal_string(mom['radius'],8)}")
    print(f"spectrum certificate seconds: {spec['seconds']:.3f}")
    if args.output:
        with open(args.output,"w",encoding="utf-8") as f:
            json.dump(_jsonable({"spectrum":spec,"moment_certificate":mom,"vector":vec}),
                      f,ensure_ascii=False,indent=2)
            f.write("\n")


if __name__ == "__main__":
    main()
