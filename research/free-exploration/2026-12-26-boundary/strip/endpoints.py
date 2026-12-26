"""Private pair, both parity sectors, arbitrary physical states at either time end."""
from fractions import Fraction as R
from itertools import product


def quaternion(i,j):
    if i*j == 0:
        return 1,i+j
    if i == j:
        return -1,0
    return (1 if (j-i) % 3 == 1 else -1), 6-i-j


def rot(x,z,u):
    # Signed basis image of X U Z^*. Dot with V gives the half-trace.
    a,y = quaternion(x,u)
    b,k = quaternion(y,z)
    return a*b*(1 if z == 0 else -1), k


def test():
    # The Haar values below use integral x_i x_j = delta_ij/4.
    # Project W(2 U_i) onto 2 V_j. The image norm squared in the
    # orthogonal complement is the diagonal of (W^2)_low-(W_low)^2.
    for x,z in product(range(4), repeat=2):
        mat = [[R(s*(k == j),4) for s,k in
                (rot(x,z,u) for u in range(4))] for j in range(4)]
        for i,j in product(range(4),repeat=2):
            ij = int(i == j)
            small = sum(row[i]*row[j] for row in mat)
            if small != R(ij,16) or R(ij,4)-small != R(3*ij,16):
                raise ArithmeticError((x,z,i,j))
    print('low spin, low and high projected squares', R(1,16), R(3,16))
    for w in (R(101,100), R(1)):
        q = R(9,25)
        det = (R(3,4)-w/4-q)*(R(11,4)-w-q)-3*w*w/16
        print('w', w, 'test at', q, 'odd determinant', det,
              'even margin', R(3,2)-w-q)
        if w == 1 and min(det, R(3,2)-w-q, R(3,4)-w/4-q) <= 0:
            raise ArithmeticError(w)
    print('budget for external time', R(7,50)+2*R(9,100)+R(1,25))
    print('non-invariant vertex bound', R(3,4)/(2*3))


if __name__ == '__main__':
    test()
