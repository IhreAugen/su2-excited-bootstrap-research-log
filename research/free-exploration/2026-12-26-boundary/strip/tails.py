"""Exact contraction check for a band of squares with two private links per square."""
from fractions import Fraction as R
from math import isqrt


def require(q, detail):
    if not q:
        raise ArithmeticError(detail)


def bounds(q):
    """Two-sided exp(q) for nonnegative q, geometric bound on Taylor remainder."""
    require(0 <= q < 1, q)
    total = term = R(1)
    for i in range(1,17):
        term *= q/i
        total += term
    return total, total+term*q/(17*(1-q/18))


def print_up(x, places=9):
    d = 10**places
    k = -(-x*d//1)
    return f'{k//d}.{k%d:0{places}d}'


def sqrt_up(x):
    require(x >= 0, x)
    d = 10**18
    y = R(1+isqrt(x*d*d//1), d)
    require(y*y > x, x)
    return y


w, zeta, tau = R(101,100), R(101,100), R(1,25)
B, C, D, E = R(14,100), R(10,100), R(9,100), R(115,1000)
g = R(147,50)
X = w*w*zeta
rates = [(R(60,100),R(69,100)), (R(78,100),R(84,100))]


def schur(p):
    return 5-p-w*w*(R(1,2)/(3-p)+R(1,2)/(4-p)+4/(5-p))


def transform(p, j):
    """Integral of u^j exp(p u) Z(u)."""
    require(j in (0,1) and p < 3 and schur(p) > 0, (j,p))
    def ri(q):
        return 1/(q-p)**(1+j)
    base = (ri(3)+6*ri(5)+9*ri(7)-16*ri(6))/256 + (ri(3+g)-ri(6))/8
    h = R(11,250)/(3-p)+R(27,200)/(7-p)
    k = 1/schur(p)
    if not j:
        return base+w*w*h*h*k
    hp = R(11,250)*ri(3)+R(27,200)*ri(7)
    kp = k*k*(1+w*w*(ri(3)/2+ri(4)/2+4*ri(5)))
    return base+w*w*(2*h*hp*k+h*h*kp)


def estimates():
    x = B+tau
    l = x+2*D
    print('w zeta tau X', w, zeta, tau, X)
    rough = (3-g)*(8-w-g)-w*w/4
    det = (3-g)*(8-g-w*w/(4*(15-w-g)))-w*w/4
    print('one-copy rough determinant', rough, 'three-block determinant', det)
    require(15-w-g > 0 and 3 > g and det > 0, g)
    pp = 2*l+max(max(r) for r in rates)
    print('two-copy max abscissa and Schur complement', pp, schur(pp))
    require(pp < 3 and schur(pp) > 0, pp)
    for i, caps in enumerate(((B,C),(D,E))):
        for j, cap in enumerate(caps):
            d = rates[i][j]
            p = 2*l+d
            y = transform(p,j)
            if i:
                fact = X*bounds(C+E)[1]
                extra = R()
            else:
                y = (bounds(4*E)[1]*y - 2*bounds(2*E)[0]*transform(p-2*D,j)
                     + transform(p-4*D,j))
                fact = X*bounds(C)[1]
                extra = R(1,4)/(g-x)**(1+j)
            ans = fact*(extra+sqrt_up(y/d**(1+j)))
            print('BCDE'[2*i+j], 'd', d, 'upper', print_up(ans), '<', cap,
                  'ratio <=', print_up(ans/cap))
            require(ans < cap, (i,j,ans))
            if i:
                print('  same majorant without parent exclusion at these budgets',
                      print_up(ans*bounds(E)[1]))


if __name__ == '__main__':
    estimates()
