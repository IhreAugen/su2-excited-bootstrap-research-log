"""Rational arithmetic for the dressed line and small-time spectral tails.
Pressure inputs are independently certified in ../pressure, not fitted here.
"""
from fractions import Fraction as Q


def check(value,label):
    if not value:
        raise ArithmeticError(label)


def up(x,k=12):
    n=-(-10**k*x.numerator//x.denominator)
    return f'{n//10**k}.{n%10**k:0{k}d}'


def general():
    x=Q(1,4)  # worst endpoint of the dimensionless parameter interval
    t=x**5
    s=x**3/4
    B=Q(9,2)
    exp=Q(9,8)
    check(1/(1-(8+B**2)*s)<=exp,'exp')
    check(1+3*t/2<Q('1.001')**2,'b')
    check(Q('1.001')**2*exp**2*Q(15,8)<=Q(8,5)**2,'a')
    check(Q(8,5)*x**4<=Q(1,160),'a upper')
    loss=3+Q(9,16)*x**3+Q(8,5)*(1+Q(1,160))**3
    check(loss<5,'exponent')
    print('general word loss coefficient <=',up(loss))
    check(Q(3,2)**2*2<=(Q(13,4)-Q(9,8))**2,'independent edges')
    print('non-cofacial log loss <=',Q(13,4))


def dressed():
    low=Q('0.08185266')
    high=Q('0.02538')
    z=Q('0.37298082')
    w=2*(low-high)
    tau=Q(1,50)
    adjoint=Q('0.644')
    check((adjoint**2+1)**2>=2,'spin one')
    beta=adjoint+8*tau
    check(1-(4*tau)**2/2>4*tau,'Jacobi sign')
    # Three directions for the unperturbed step. Each staple has one
    # private longitudinal leg, two transverse legs charged twice each.
    longitudinal=3*(1-8*tau*w+16*tau**2*z)
    diversions=4*(1+2*2)*tau**2*(2+z)
    per_link=(longitudinal+diversions)/4
    check(per_link==Q(3,4)-6*tau*w+(10+17*z)*tau**2,'cost')
    def bound(n):
        return per_link*(1+3*beta**(n-1))/(1-3*beta**n)
    print('w >=',w,'z <=',z,'tau',tau,'beta',beta)
    print('line term',up(longitudinal),'staples',up(diversions),'Rayleigh factor',up(per_link))
    for n in [20,24,28,32,36,40,48,56,57,58,59,60,64,80]:
        print(n,up(bound(n)))
    check(bound(60)<Q('0.742994'),'line bound')
    first=next(n for n in range(6,100) if 3*beta**n<1 and bound(n)<Q('0.743'))
    check(bound(first-1)>=Q('0.743'),'threshold')
    print('first certified L for 0.743',first)
    eps=Q(7,1000)
    t=Q(1,500)
    rate=2*eps*t-Q(13,4)*t*t
    check(rate>=Q(3,200000),'weight exponent')
    print('straight-line weight exponent',rate,'optimized quadratic',4*eps**2/13)


if __name__=='__main__':
    general()
    dressed()
