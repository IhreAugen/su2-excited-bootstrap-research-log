"""Reconstruct the six scalar budgets without importing the handoff programs.

First build coupling-independent series. Sum omitted products one column at
a time. A comparison with stored outputs belongs to replay.py only.
"""
from fractions import Fraction as Q
from functools import lru_cache
import json


def need(x, reason):
    if not x:
        raise ArithmeticError(reason)


CASES = [('1/50', 16, 1640), ('3/125', 18, 1660), ('3/100', 20, 1700),
         ('1/20', 32, 1920), ('1/16', 46, 2170), ('3/40', 90, 2570)]
CUT = Q(33, 10)
# Build the seed constants from the channels. All inputs are dimensionless.
V = Q(4, 3)
BOND = Q(1, 12)-Q(1, 4)*(Q(1, 4)/Q(3, 2)+Q(3, 4)/Q(7, 2))
SELF = 2*Q(1, 12)-Q(1, 20)
SHIFT = -(SELF+24*BOND)
A2 = Q(2, 27)*(Q(9, 4)*Q(2, 3)+6*Q(3, 2)*(1+Q(35, 39)))
R1 = (Q(9, 4)*Q(8, 5)+9*(3+Q(13, 7)))/9


def first_true(predicate, high):
    lo = 0
    need(predicate(high), 'bisection bracket')
    while lo < high:
        mid = (lo+high)//2
        if predicate(mid):
            high = mid
        else:
            lo = mid+1
    return lo


def vacuum(r):
    # Least grid supersolution of A = V*r + (A2-V^2)*r^2 + A^2.
    scale = 2*10**64
    target = (V*r+(A2-V**2)*r*r)*scale**2
    k = first_true(lambda k: k*(scale-k) >= target, scale//2)
    b = Q(k, scale)
    need(V*r+A2*r*r <= b < Q(1, 2), 'small root interval')
    return b


@lru_cache(None)
def series(N):
    # u and c below are coefficients of powers of r, without r^n.
    a = [Q(0), V, A2]
    for n in range(3, N+1):
        a.append(sum((1 if j*2 == n else 2)*a[j]*a[n-j]
                     for j in range(1, n//2+1)))
    u = [Q(1), R1]
    c = [Q(0), Q(0), SHIFT]
    for n in range(2, N+1):
        if n > 2:
            row = []
            if n % 2 == 0 or n >= 47:
                row.append(u[n-1]/12)
                for j in range(n-1):
                    i = n-j
                    div = 2 if j and i <= 46 and i % 2 == 0 else 1
                    row.append(a[i]*u[j]/div)
            c.append(3*sum(row, Q(0)))
        # Start with E/(E-3) <= 3, subtract the explicit B_1 saving.
        full = 6*sum(a[n-j]*v for j, v in enumerate(u))
        folded = sum(c[n-j]*u[j] for j in range(1, n))
        u.append(full-Q(8, 7)*V*u[-1]+Q(2, 3)*folded)
    return a, u, c


def at(r, N):
    return [[v*r**k for k, v in enumerate(p)] for p in series(N)]


def omitted(a, u, c, b):
    # For each column degree j, only degrees i >= N+1-j survive.
    N = len(u)-1
    return sum(x*(2*(b-sum(a[:N+1-j]))+sum(c[N+1-j:], Q(0))/3)
               for j, x in enumerate(u))


def short(r, b, alpha):
    a, u, c = at(r, 3)
    w = omitted(a, u, c, b)
    # Partition by vacuum order i=1,2,3,>=4.
    wp = r*u[3]/12 + a[2]*sum(u[2:]) + a[3]*sum(u[1:]) + (b-sum(a))*sum(u)
    g = Q(2, 3)*sum(u[1:])
    D0 = Q(1, 3)-2*b-g*alpha
    need(min(w, wp, D0) > 0, 'short bound positivity')
    # Maximize the linear loss over the two nontrivial vertices.
    p = min(w, wp)
    loss = max(A+alpha*(w-A+g*A)/D0 for A in (0, p))
    return 3-c[2]-3*loss, dict(D0=D0, w=w, wp=wp, p=p)


def rooted(x, upper):
    scale = 10**10
    k = first_true(lambda t: t*t >= x*scale*scale, 4*scale)
    if not upper and k*k > x*scale*scale:
        k -= 1
    return Q(k, scale)


def count(r):
    b = vacuum(r)
    alpha = r/12+b-V*r
    return b, alpha, alpha*3/(CUT-3)+b*9/(Q(9, 2)-CUT)


def budget(r, N, C):
    b, alpha, k = count(r)
    need(k < 1, 'cut')
    _, u, c = at(r, N)
    U, d, d2 = sum(u), sum(c), c[2]
    ell = (r/3+b-V*r)/(4-8*b)
    s = (Q(3, 4)-24*ell*U)*Q(10, 11)
    need(s > 0 and Q(3, 4)+24*ell < Q(121, 100), 'Gram')
    rho = Q(N+6, N+1)
    a1, u1, c1 = at(r*rho, N)
    bp = vacuum(r*rho)
    W = omitted(a1, u1, c1, bp)
    E = (N+2)*(N+4)
    need(W > 0 and ((N+3)*(N+5))**2 < rho*E**2, 'weighted tail')
    z = W*E*(E*(1+2*bp)+3+sum(c1))/rho**(N+1)
    eps = 5*z/s
    cost = (6*sum(c[3:])+d*d+2*eps)/r**4
    center = 9-6*d2
    radius = C*r**4
    slack = CUT**2-9-6*d2-radius
    need(center > radius and slack > 0, 'window')
    short_value, witness = short(r, b, alpha)
    return dict(r=r, N=N, b=b, alpha=alpha, count=k, ell=ell, U=U, d=d, D2=d2,
                sigma=s, rho=rho, W=W, z=z, eps=eps, C_min=cost, C=C,
                lo=rooted(center-radius, False), hi=rooted(center+radius, True),
                cutoff_slack=slack, short=short_value), witness


def run():
    rows, elim = [], {}
    for value, N, C in CASES:
        row, witness = budget(Q(value), N, C)
        need(row['C_min'] < C, value+' insufficient allowance')
        rows.append(row)
        elim[value] = witness
    failures = {}
    for N, C in ((46, 2164), (20, 2170)):
        row, _ = budget(Q(1, 16), N, C)
        need(row['C_min'] >= C, 'negative control passed unexpectedly')
        failures[f'r=1/16 N={N} C={C} cost'] = row['C_min']
    k = count(Q(1, 10))[-1]
    need(k >= 1, 'negative cut passed unexpectedly')
    failures['r=1/10 count'] = k
    return dict(rows=rows, elimination=elim, rejected=failures)


if __name__ == '__main__':
    print(json.dumps(run(), default=str, indent=2))
