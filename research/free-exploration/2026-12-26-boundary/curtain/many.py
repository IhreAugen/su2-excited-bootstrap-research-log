"""Check constants for the many-contact estimate with rational arithmetic."""
from fractions import Fraction as Q
from math import prod

def check(x,label):
    if not x:
        raise ArithmeticError(label)


def gradient():
    a=Q(59,500)
    g=Q(6,5)
    norm2=1+2*a
    check(norm2**4<4,'tensor norm')
    # sqrt(C_U) times initial vector: norm <= sqrt(3a/4)*norm^3
    # plus the derivative of the insertion, at most sqrt(3)/2 times 2.
    check(Q(3,4)*a*norm2**3<1,'energy of input')
    check(3+8*(2+Q(25,9))<42,'Duhamel')
    check(4*2*2*42+4+16<1000,'rotation derivative')
    check(4*(2*1000**2+2*100**2*(1+1/(2*g)))<10**8,'gradient squared')
    check(8*Q(3,20)>1 and 1/Q(3,20)+1/Q(36,25)<8,'open and closed charges')
    print('private endpoint norm < 2, angular energy norm < 42, derivative < 1000 per sqrt(step)')
    print('charge rate',Q(1,8),'normalized gradient scale',10**4)


def tilt():
    b=Q(99,1000)
    eps=Q(1,1000)
    check(1-8*b>eps**2 and 1+8*b<2,'unweighted Poisson')
    check(1/(2-16*b)<3,'real covariance')
    check(3*10**8*2**4<10**12,'support distances')
    check(100<64*2 and 1+Q(99,100)+Q(99,100)**2/2>2,'polynomial loss')
    check(4*10**4*2<=500**2,'order two')
    remain=(1-4*b)/2+1-12*b
    check(2<(Q(3,2))**2,'sqrt two')
    drift=9*eps/2
    diag=(9*eps/2+6*eps)
    check(Q(1,2)>drift and remain-diag>=Q(1,10),'weighted complex Poisson')
    check(eps/(1-eps)<Q(1,3),'complex normalization')
    check(Q(2,3)/8-Q(1,300)>=Q(2,25),'temporal reserve')
    check(Q(17,20)*Q(2,3)>Q(1,25),'vacuum cuts')
    check(50<2**6 and 2**3*4*10**7<=1000**3,'order factor')
    print('tilt radius scale',eps,'unperturbed',remain,'perturbed',remain-diag)


def tree():
    z=Q(13,10)
    F=Q(26,25)
    tau=Q(1,1000)
    xi=Q(101,100)
    reserve=Q(41,40)
    a=Q(1,25)
    # log(2) > 2/3 by integrating 1/x on [1,2] about the midpoint.
    check(xi**6<2 and xi**2<2,'spatial weight')
    check(2/(a-2*tau)<53 and 1+2*9<=19,'relative-time and anchor sums')
    check(4+2*4*3+2*4<=40,'port count')
    check(40*z*F**3/4<15,'face price')
    scale=10**12
    child=Q(15*25*53*19**2*8000,scale)
    check(child<Q(1,16),'child')
    extra=Q(8000,scale)*(1+1/(1-child))
    check(extra<Q(1,10**6),'incidences')
    check(Q(4546,1000)+extra/(a-tau)<9,'root integral')
    check(min(F-1,Q(8475,10**6),Q(39169,10**6))>extra,'all occupied cells')
    penalty=Q(4,3)/(Q(1,200)**2*Q(3,100)**5)
    check(penalty<=(Q(5,4))**128 and z>xi*reserve*Q(5,4),'graph budget')
    n=1
    while (n+1)**5>reserve*n**5:
        n+=1
    price=324*9*z*F**3*n**5/reserve**n
    check(price<10**14,'marks')
    print('fan, per child',child,'residual per occupied side <=',extra)
    print('marked maximum at',n,'strict upper',price.numerator//price.denominator+1)
    for p in (2,3,4,8,16,64):
        W=(scale*p**4)**p
        k=1
        while 5**k<4**k*W:
            k+=1
        print('p',p,'least n at zero ordinary cycles, one expensive component',k)


def cuts():
    # Test inclusion-exclusion in a tensor product with different gaps
    # visited by different replicas. The union, not an individual factor,
    # must cross every cut.
    from itertools import product
    count=0
    for m in range(1,4):
        for p in range(1,7):
            # Enumerate all local excitation choices for small tensor products.
            if m*p>12:
                continue
            for states in product(range(1<<m),repeat=p):
                def vacuum_on(j):
                    return all(not (states[j]>>a)&1 for a in range(m))
                vacuum=[vacuum_on(j) for j in range(p)]
                val=sum((-1)**s.bit_count()*prod(vacuum[j] for j in range(p) if (s>>j)&1)
                        for s in range(1<<p))
                check(val==int(all(states)),'cut projection')
                count+=1
    print('vacuum-cut inclusion-exclusion through six gaps, configurations',count)


if __name__=='__main__':
    gradient()
    tilt()
    tree()
    cuts()
