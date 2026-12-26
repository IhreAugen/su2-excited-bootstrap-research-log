"""Exact local integrals and absolute constants for any doubled closed surface."""
from fractions import Fraction as Q
from itertools import product
from math import comb,prod

def require(ok,note):
    if not ok:
        raise ArithmeticError(note)


def vertical(omitted,zero,one,g):
    # Integral in x=gamma*u; one counts singly active endpoints, always even per face.
    require(one%2==0,'closed vertex status')
    if not omitted:
        return Q(1)
    return sum((-1)**(i+j)*comb(zero,i)*comb(one//2,j)/
               (omitted+(Q(3,2)*i+2*j)/g)
               for i in range(zero+1) for j in range(one//2+1))


def local(bits,g):
    square=Q(0)
    factors=0
    for flags in product(range(2),repeat=4):
        if not any(flags):
            continue
        kinds=[bits[i]+bits[(i+1)%4] for i in range(4)]
        if any(h and not e for e,h in zip(flags,kinds)):
            continue
        live=[h for e,h in zip(flags,kinds) if e]
        r=4-len(live)
        v=vertical(r,live.count(0),live.count(1),g)
        weight=prod(Q(1,3) if h==2 else Q(1,4) for h in live)
        square+=v**2*Q(19,12)**r*weight
        factors+=1
    return square,factors


def scaled_max(C,a,z,power=0,marked=False):
    def y(k):
        return C*(a/z)**k*k**power*(2*(2*k-1)*Q(21,22)**k if marked else 1)
    # The positive successive ratio is nonincreasing.
    n=6
    while y(n+1)>y(n):
        n+=1
    return n,y(n)


def run():
    g=Q(18,25)
    require(Q(19,12)**2>=Q(5,2),'holder loss')
    A=Q(9,25)
    r=Q(3,4)
    H=1+3*r**3
    for row in product(range(2),repeat=4):
        w,k=local(row,g)
        bound=(A*r**sum(row))**2
        print('corner flags',''.join(map(str,row)),'choices',k,'square',w,'vs',bound)
        require(w<=bound,'four corners')
    z=Q(439,1000)
    t=Q(11,10)
    terms=((H**2,t*A*H/(4*g**2),0),(Q(96),t/(9*g**2),1),(Q(8),t/(8*g**2),0))
    for C,x,k in terms:
        print('prefactor',C,'area weight',x,'power',k)
        require(x<z,'countable surfaces')
    print('vertex weight',H,'spatial test',z)
    for marks,bound in [(False,8),(True,200)]:
        values=[scaled_max(C,x,z,k,marks) for C,x,k in terms]
        ans=3*g*z**2*sum(q for n,q in values)
        print('marked',marks,'max at',*(n for n,q in values),
              'ceiling in millionths',-(-ans.numerator*10**6//ans.denominator))
        require(ans<bound,ans)


if __name__=='__main__':
    run()
