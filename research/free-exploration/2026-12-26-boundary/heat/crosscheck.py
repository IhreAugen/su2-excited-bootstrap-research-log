"""Floating check in log heat time, independent of the rational quadrature."""
import math


def at(s, h, gamma):
    # Use the value and derivative of the *kinetic* loss in kappa
    # before extracting 1-exp(-1.5*s).
    r = math.exp(-1.5*s)
    u = -math.expm1(-1.5*s)
    j = -math.expm1(-s)
    c = 44/75
    q = 0.3
    y = r*q/(1+c*u*q)
    slope = gamma*(1-r/(1+c*u*q)**2)
    omega = 1.10*u + slope*q-gamma*(q-y)
    d = (8*r/3+c*u)
    # For fixed s the envelope is omega - slope*k
    # + velocity^2*k / (1+d*k). Minimize its maximum per unit distance.
    velocity = math.sqrt(slope+omega*d)
    speed = velocity*math.sqrt(j/(h*r))
    opt = (velocity/math.sqrt(slope)-1)/d
    kinetic = gamma*(opt-r*opt/(1+c*u*opt))
    tangent = gamma*(q-y)+slope*(opt-q)
    if kinetic < tangent-2e-12:
        raise ArithmeticError("wrong tangent sign")
    work = omega - slope*opt + velocity**2*opt/(1+d*opt)
    return 1/speed, 2*work/speed


def trapezoid(start, h, gamma, n, channel):
    a = math.log(start)
    step = (math.log(64)-a)/n
    terms = []
    for i in range(n+1):
        s = math.exp(a+i*step)
        terms.append(s*at(s, h, gamma)[channel]*(0.5 if i in (0,n) else 1))
    return step*math.fsum(terms)


if __name__ == "__main__":
    print("floating only: eta sigma log-grid 8192 and 16384, time then main cost")
    for h, gamma, starts in [(0.9, 16/13, (0.0008, 1e-6)), (1., 1., (.0019, 1e-6))]:
        for sigma in starts:
            a, b, c, d = (trapezoid(sigma if j==0 else 1e-9, h, gamma, n, j)
                          for j in [0,1] for n in [8192,16384])
            if max(abs(a-b), abs(c-d)) > 1e-6:
                raise ArithmeticError("grid comparison")
            print(h, sigma, *[format(x,'.6f') for x in [a,b,c,d]])
