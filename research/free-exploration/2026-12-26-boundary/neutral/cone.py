"""Exact outward bounds for the imaginary frequency cone and finite-period estimates."""
from bounds import Q,check,up,sqrt_up,single_m,sheet_m,single_v,sheet_v


def exp_bounds(x,n=90):
    # All omitted terms are positive and their successive ratios are at most x/(n+2).
    check(0<=x<n+2,'exponential range')
    term=Q(1)
    a=term
    for i in range(1,n+1):
        term*=x/Q(i)
        a+=term
    return a,a+term*x/(n+1)/(1-x/Q(n+2))


def envelope():
    x=Q(3)
    a,b=exp_bounds(x)
    c=(b+1/a)/2
    nu=Q(30,7)
    check(nu**2>8 and 9+c<=nu**2+16/nu**2,'weighted growth')
    print('cosh(3) <=',up(c,10),'growth <=',nu,'decay >=',x/nu)
    for w in [Q('.1'),Q('.25'),Q('.5'),Q(1),Q(2),Q(3),Q(4)]:
        d=1
        while exp_bounds(d*w*x/nu)[0]<4:
            d+=1
        print('infinite half spaces, frequency',w,'d',d,
              'rho <=',up(1/exp_bounds(d*w*x/nu)[0]))
    for T in [4,8,12,24,48,96]:
        # use an elementary lower bound pi > 3.14
        w=Q('6.28')/T
        d=1
        while exp_bounds(d*w*x/nu)[0]<4:
            d+=1
        print('infinite cylinder, time circle',T,'nonzero frequencies d',d,
              'rho <=',up(1/exp_bounds(d*w*x/nu)[0]))


def green(w):
    a=w*w-9+16/(w*w)
    check(w*w>8 and a>1,'outside growth')
    s=sqrt_up(a*a-1,21)
    # lower bound with the same positive radical
    z=(a*a-1)/s
    u=1/(a+z)
    return u,z


def high(w,j,L,m,b):
    check(1<=j<=L//2 and L>=6,'distance')
    s,z=green(w)
    invg=1+(b/w)**2 if w<=b else 1/(1-b/(2*w))
    return (8/m)*(1-4/w**2)*invg*(s**j+s**(L-j))/((1-s**L)*z)


def short_distance():
    print('finite-period one-side nonlinear tests')
    for name,m,v,c,b,start in [
        ('one',single_m,single_v,7,Q('5.656'),Q('3.30')),
        ('plane',sheet_m,sheet_v,10,Q('7.359'),Q('3.44'))]:
        check(v/4+sqrt_up(Q(c,2))<=b,'first spectral moment')
        for w in [start,Q(4),Q(5),Q(8),Q(10),Q(100)]:
            a=high(w,2,6,m,b)
            check(a< Q(1,16),'adjacent')
            print(name,'frequency',w,'rho <=',float(up(sqrt_up(a),10)))
    nu=Q(30,7)
    w=Q('3.44')
    cost=8*w**2/(sheet_m*nu*(nu-w))
    check(cost<17,'time split')
    print('cost <=',up(cost))
    for w,j in zip(map(Q,['.01','.05','.1','.25','.5','1','1.5','2','2.5','3']),
                   [2801,466,213,75,33,15,9,7,5,4]):
        y=Q(7,10)*w*j
        B=(18+y)*(1+(Q('7.359')/w)**2)/exp_bounds(y)[0]
        check(B<Q(1,16),'outside cone')
        # Above 3.44 we use the adjacent bound or the same Green expression with j.
        q=high(Q('3.44'),4,8,sheet_m,Q('7.359'))
        print('plane frequency',w,'j',j,'d',(j+1)//2,'Lmin',2*j,
              'rho <=',float(up(sqrt_up(max(q,B)),10)))


def main():
    envelope()
    short_distance()


if __name__=='__main__':
    main()
