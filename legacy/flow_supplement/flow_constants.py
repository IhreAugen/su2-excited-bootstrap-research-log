#!/usr/bin/env python3
"""Conservative cubic SU(2) spectral-flow radii and rank densities.

Every huge quantity is represented by its binary logarithm bound. No attempt
is made to allocate the support volume. No nonstandard libraries or floats
are used to verify robustness margins.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from math import factorial
import json

def need(condition, message):
    if not condition:
        raise ValueError(message)

def ceilq(x):
    return -(-x.numerator // x.denominator)

def ceil_log2_positive(x):
    """The exact integer ceil(log2(x)), incl. values smaller than 1."""
    x = F(x)
    need(x > 0, "positive argument needed")
    n = x.numerator.bit_length() - x.denominator.bit_length()
    if n >= 0:
        enough = (x.denominator << n) >= x.numerator
    else:
        enough = x.denominator >= (x.numerator << -n)
    return n if enough else n + 1

def compute(r, eps):
    need(0 < r <= F(1,64) and 0 < eps <= 1, "certified range violated")
    narrow = r <= F(1,100)
    velocity_bound = 1 if narrow else 2
    need(32*3*r < velocity_bound, "physical LR rate exceeds chosen velocity")
    delta = F(1,2) if narrow else F(1,16)
    a = delta / 40
    time_factor = 8 if narrow else 16
    # Integral of sinc^(40) on |at|<=1, and integration of the power tail.
    B = F(6,5)**40
    M = B/a
    D = 2*M*(factorial(38)*8**38 + (1+time_factor/a)**38 + 1)
    J = 2**40*D*375**2*3**10
    f = 2*r*J + F(1,4)*16*r*3**10
    # H=4^10+64*5^10*f*exp(2f), using exp(x)<=2^(2x) for x>=0
    Hlog = 1 + max(20, ceil_log2_positive(64*5**10*f)+ceilq(4*f))
    # k-box |k|_inf<=2^-K; energy increment <4000*H*2^-K <= eps.
    K = Hlog + ceil_log2_positive(F(4000)/eps) + 1
    # Rank/(3V) liminf >= (2^-K/pi)^3/3 > 2^-Qexact.
    Qexact=3*K+8
    # Choose approximation error <= 0.5 * sqrt(2^-Qexact).
    eta_log=(Qexact+1)//2+1
    # alpha_r(chi) radius bound <=32*rJ*exp(2*rJ)*(1+R/2)^-10.
    alpha_pref_log=ceil_log2_positive(32*r*J)+ceilq(4*r*J)
    support_log=max(2,1+ceilq(F(eta_log+alpha_pref_log,10)))
    need(10*(support_log-1)>=eta_log+alpha_pref_log,"insufficient radius exponent")
    need(K>=Hlog+ceil_log2_positive(F(4000)/eps),"insufficient wavevector precision")
    need(2*(eta_log-1)>=Qexact,"insufficient operator approximation precision")
    # A dyadic finite-volume convergence modulus. target = eps in energy units.
    tol_log = ceil_log2_positive(1/eps)
    s_log = max(0,ceilq(F(Hlog+tol_log+10,7)))
    errorlog = ceil_log2_positive(384*f) + ceilq(4*f)
    rad_log = max(2,1+ceilq(F(errorlog+3*(s_log+2)+tol_log+5,10)))
    L_log = max(6+max(rad_log,s_log),Hlog+tol_log+16)
    need(7*s_log >= Hlog+tol_log+10,"hopping tail modulus")
    need(10*(rad_log-1) >= errorlog+3*(s_log+2)+tol_log+5,"open operator error modulus")
    need(L_log >= Hlog+tol_log+16,"momentum mesh modulus")
    return dict(r=str(r),window_padding=str(eps),binary_conventions={
        "H_log":"H <= 2^H_log",
        "momentum_log":"use kappa=2^(-momentum_log)",
        "exact_weight_log":"liminf exact single-face weight >= 2^(-exact_weight_log)",
        "radius_log":"local observable on B_R(four face links), R=2^radius_log",
        "local_weight_log":"GNS local unnormalized weight >= 2^(-local_weight_log)"},
        H_log=Hlog,momentum_log=K,exact_weight_log=Qexact,radius_log=support_log,
        local_weight_log=Qexact+2,
        volume_modulus={"target_energy_error":str(eps),"hopping_cutoff_log2":s_log,
                        "open_radius_log2":rad_log,"eventual_L_log2":L_log,
                        "meaning":"for every L >= 2^eventual_L_log2, |Delta_L - m| < target_energy_error"})

def main():
    p=ArgumentParser()
    p.add_argument('--r',type=F,default=F(1,5000))
    p.add_argument('--padding',type=F,default=None)
    a=p.parse_args()
    e=a.r**4 if a.padding is None else a.padding
    print(json.dumps(compute(a.r,e),indent=2))

if __name__=='__main__':
    main()
