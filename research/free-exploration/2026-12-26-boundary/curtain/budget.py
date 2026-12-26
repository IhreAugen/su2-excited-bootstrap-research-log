"""Exact private-transfer bounds. Energies are in the original time units."""
from fractions import Fraction as Q


def check(ok,label):
    if not ok:
        raise ArithmeticError(label)


def bound(r,g,a,lam,degree,tau,odd=Q(9,25),verbose=True):
    # Jointly even complement of constants. Off-diagonal squared norms
    # from (1,1) to (2,2), then to (2,0)+(0,2), by diagonal SO(4) type.
    tests={}
    def test(key,x):
        tests[key]=x
        if verbose:
            print(key,x,f'{float(x):.12g}')
        return x
    def residual(prefix,s,b,single,drive=0):
        high=test(prefix+' >=4',4-s-b)
        v=test(prefix+' 20,02',2-s-b*b/(6*high))
        test(prefix+' skew',Q(3,2)-s-b*b/(6*high))
        test(prefix+' traceless',Q(3,2)-s-b*b/(9*high)-b*b/(6*v))
        if single:
            high=test(prefix+' class-2',4-s-b*b/(4*(Q(15,2)-s-b)))
        test(prefix+' class-1',Q(3,2)-s-b*b/(4*high)-drive)
    residual('decay',g,r,False)
    residual('rotation',lam,5*r/4,True,r*r/(16*lam*a*(1+a)))
    x=Q(3,4)-r/4-odd
    y=Q(11,4)-r-odd
    test('odd low',x)
    test('odd det',x*y-3*r*r/16)
    test('cycle',3*odd-tau)
    test('temporal Schur',1-2*degree*a*g/(g*g-tau*tau))
    check(0<lam<1 and 0<tau<g<Q(3,2) and 0<r<2 and a>0 and odd>0,'parameters')
    return tests


def main():
    r,g,a,lam=Q(1),Q(6,5),Q(59,500),Q(2,3)
    for d,t in ((4,Q(11,20)),(5,Q(3,20))):
        print('r g a lambda degree tau',r,g,a,lam,d,t)
        tests=bound(r,g,a,lam,d,t)
        check(min(tests.values())>0,tests)
    for params in ((r,g,a,lam,4,Q(14,25)),(r,g,Q(117,1000),lam,4,Q(11,20)),
                   (r,g,a,lam,6,Q(1,100))):
        fail={k:v for k,v in bound(*params,verbose=False).items() if v<=0}
        print('failed test',*params,*(f'{k}={v}' for k,v in fail.items()))
        check(fail,'negative control')


if __name__=='__main__':
    main()
