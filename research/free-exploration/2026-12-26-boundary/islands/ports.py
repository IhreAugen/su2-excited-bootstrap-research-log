"""Check the constants in the multiple contact proof using rational bounds."""
from fractions import Fraction as F
from math import factorial,comb


def require(x,name):
    if not x:
        raise ArithmeticError(name)


def exponential_above(a,u):
    # u in [0,1)
    return 0<=u<1 and a>=1/(1-u)


def series_power(m,t):
    # (1-t) sum i^m t^(i-1) = 1 + t sum_(j<m) C(m,j) sum i^j t^(i-1)
    a=[]
    for i in range(m+1):
        a.append((1+t*sum(comb(i,j)*a[j] for j in range(i)))/(1-t))
    return a[-1]


def main():
    tau=F(1,1000)
    eta=F(17,1000)
    radius=500
    K=F(1,2**23)
    H=40
    z=F(1,2**64)
    g=F(11,10)
    zeta=F(57,50)
    require((eta-tau)*radius==8,'integer radii')
    require(eta+8*K+F(1,2*radius)<F(3,125),'vertical')
    require(exponential_above(F(111,100)/g,4*8*2*radius*K),'mass')
    q=F(111,100)/zeta
    require(1/(1-q)<=H,'marked patch')
    print('patch entry',1/(1-q),'vs',H)
    require(4*4*2*radius*K*2<F(1,100),'overlap branches')
    require(sum(F(199,100)**i/factorial(i) for i in range(7))>7,'ratio')
    total=F(100,99)*series_power(7,F(1,7))
    require(total<200,'radii')
    print('radius sum',total,'vs 200')
    require((1+4+6)*8*2*radius*H<2**22,'patch children')
    D=2**12*2**22*200
    A=3*13*4*radius
    ratio=D*A*z
    root=4*ratio**2/(A*(1-ratio))
    require(0<ratio<1 and root<K,'sheet branch')
    print('sheet ratio',ratio,'root',root,'vs',K)
    step=F(301,300)
    require(g**512*z>step**1025,'marks and distance')
    n=1
    while (n+1)**2>n*n*step:
        n+=1
    cost=K*(F(1025,512)*n)**2/step**n
    print('two marks maximum at',n,'upper millionths',-(-10**6*cost.numerator//cost.denominator))
    require(cost<1,'marks')


if __name__=='__main__':
    main()
