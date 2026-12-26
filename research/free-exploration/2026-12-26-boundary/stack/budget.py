"""Uniform-in-volume budgets for the matched planes. Rational upper and lower bounds."""
from fractions import Fraction as Q


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def exp_upper(x):
    term = out = Q(1)
    require(0 <= x < 1, x)
    for k in range(1, 13):
        term *= x/k
        out += term
    return out + (term*x/13)/(1-x/14)


def show(x):
    # Decimal rendering only. All comparisons use exact rational inequalities.
    return f'{float(x):.11g}'


c, g, a = Q(9, 25), Q(6, 5), Q(59, 500)
alpha, d = Q(35, 100), Q(112, 100)
D, b = Q(25, 16), Q(84, 100)


def constants():
    # Use upper bounds for the one-wire norms.
    require(a < alpha**2 and 1+2*a < min(d*d, Q(5, 4)), "angle")
    require((1+2*a)**4 < D*D, "four-leg block")
    require(2*alpha*Q(106, 100)*Q(58, 100) + a < Q(55, 100), "marginal")
    require(1+a < Q(106, 100)**2 and Q(1, 3) < Q(58, 100)**2, "moments")
    require((Q(5, 4)**4 + 3*Q(55, 100)**4)/4 < b*b, "vacuum plaquette")
    require(1-1/(1+2*a)**2 < Q(3, 5)**2, "dual")
    require(alpha*d < Q(2, 5), "01")
    error = alpha*Q(3, 5) + a*Q(106, 100) + a
    require(error + Q(2, 5) < 1, "diagonal")
    require(4*(1+max((1+a)/g, 1/c)) < 16, "form")
    integral = d*(2+Q(4, 3)+3/c) + alpha*d*d/c
    require(integral < 15, "smoothing")
    for k in range(1, 5):
        require(2**k <= 4*k, "incidence")
    print('smoothing', show(integral), 'angle remainder', show(error),
          'costs', show(c), show(g))


def compute(lam, tau, A):
    require(all(type(x) is Q for x in (lam, tau, A)), "exact inputs")
    e = exp_upper(8*A)
    M = 6*(b + D*((1+5*A)*e-1))
    Mprime = 6*D*(13+40*A)*e
    C = 30*D*e
    M1 = (D/2 + Q(2, 5)*b + b*A/2)*A
    C1 = 2*D + b*(Q(2, 5)+Q(5, 2)*A)
    margins = {'ball': c*A-lam*M, 'linear': c-lam*Mprime,
               'weighted': c-tau-lam*C, 'even': g-tau}
    if min(margins.values()) <= 0:
        return margins, {}
    J = alpha + A + Q(2, 5)*A*A + 15*lam*M
    J1 = A/5 + (15+(1+Q(2, 5)*A)/g)*lam*M1
    U = J/(c-tau-lam*C)
    W = (alpha+(1+Q(4, 5)*A)*A+Q(40, 3)*lam*M)/(c-lam*Mprime)
    X = (8*lam*C*U*W+(1+Q(4, 5)*A)*U +
         Q(20, 3)*(J+(tau+lam*C)*U))/(c-lam*C)
    H = Q(2, 5)*(J1+lam*C1*U)/(g-tau)+lam*b*X/2
    margins['one_site'] = 1-4*a/g-5*H
    margins['invariant'] = 2-4*a/g-8*a*g/(g*g-tau*tau)-15*H
    return margins, dict(M=M, Mprime=Mprime, C=C, M1=M1, C1=C1,
                         J=J, J1=J1, U=U, W=W, X=X, H=H)


TESTS = [('0.0005', '0.30', '0.015'),
         ('0.00085', '0.25', '0.018'),
         ('0.001', '0.22', '0.025'),
         ('0.00125', '0.10', '0.040'),
         ('0.0013', '0.05', '0.045')]
FAILURES = [('0.001', '0.25', '0.025'),
            ('0.00133', '0.01', '0.05'),
            ('0.002', '0.01', '0.05'),
            ('1', '0.01', '0.05')]


if __name__ == '__main__':
    constants()
    for row in TESTS + FAILURES:
        marg, values = compute(*map(Q, row))
        passed = min(marg.values()) > 0
        print('lambda,tau,A', *row, 'OK' if passed else 'inconclusive')
        require(passed == (row in TESTS), row)
        for section in [values, marg]:
            if section:
                print(' '.join(k+'='+show(v) for k, v in section.items()))
