"""Bounds on a one-edge central charge. Only rational arithmetic."""
from fractions import Fraction as Q
from one import require,vacuum


def budget(delta,odd):
    # Shift relative to the ground of the three branches without the square.
    # A variational upper bound on the coupled vacuum is -8194/100000.
    shift=delta-Q(8194,100000)
    a=odd-shift
    tail=Q(15,4)-1-shift
    b=2+odd-shift-1/tail
    require(min(a,b,tail)>0,'positive complement')
    loss=1/(4*a)+1/(12*b)
    t=Q(3,4)-shift-1/(6*b)
    q=Q(2,5)
    # Projector restricted to the span generated from the two singlets.
    det=(t-loss/4)*(t+2*q-3*loss/4)-3*loss*loss/16
    return t-loss/4,det,t+q-loss


def main():
    require(vacuum()<-Q(8194,100000),'vacuum comparison')
    for d,extra in [(Q(2,3),Q(3,14)),(Q(7,10),Q(7,10)),(Q(67,100),Q(3,14))]:
        order=2*d+extra
        vals=budget(d,order)
        print('charge',d,'three branches',order,'diagonal determinant rest',*vals)
        print('lower millionths',*(v.numerator*10**6//v.denominator for v in vals))
        if d==Q(67,100):
            require(vals[1]<0,'negative test changed')
        else:
            require(min(vals)>0,'charge test')


if __name__=='__main__':
    main()
