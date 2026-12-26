"""All-time two-plaquette path Poincare and conditional correlation bounds.

The floats in formatting never enter any inequality. Run from this directory.
"""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import sys
from message import check,verify,up
from moments import norms
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'innovations'))
from tilt import tilt,up_root as root


def show(label,*arr):
    print(label,*(f'{float(a):.9f}' for a in arr))


def exp_bound(x):
    check(0<=x<=2,'exponential range')
    return up(sum(x**n/factorial(n) for n in range(16))+2*x**16/factorial(16))


def partition(x,tail=True):
    check(0<=x<=2,'partition range')
    y=x*x/4
    def term(n):
        return y**n/(factorial(n)*factorial(n+1))
    return sum(term(n) for n in range(10))+(2*term(10) if tail else 0)


def tilt_check(A):
    # Linear tilt gap test at 3/2 from TILT.md
    h=Q(3,2)
    check(A<=h,'tilt')
    g=12-3*h/2
    v=5-(3*h/4)**2/g
    check(g>0 and v>0 and
        Q(1,8)>(h/16)**2/g+(Q(3,4)+(h/16)*(3*h/4)/g)**2/v,'tilt form')


def constants(box,rho,a,b,err):
    """Remainder and mixed Hessian estimates with respect to the tilt product."""
    A=a+b
    upper=partition(A)
    even=root((partition(2*A)+3)/2-2*partition(A,False))
    odd=root((partition(2*A)-1)/2)
    C=up(sum(A**(2*j)/factorial(2*j) for j in range(8))+2*A**16/factorial(16))
    show('tilt product A, Z, even, odd, cosh',A,upper,even,odd,C)
    def E(i,j,m,s):
        # absolute bound for the scalar mean after the tilt
        if (i|j)&1:
            check(m==0,'odd mean')
            return root(s)*(odd if i&1 else 1+even)*(odd if j&1 else 1+even)
        return abs(m)+root(s-m*m)*even*root(2+even**2)
    P=rho/3
    zz=zx=xx=xy=4*rho
    L=4*rho
    HP=JP=har_H=har_M=4*rho
    har_P=rho/3
    for (i,j,k),(lo,hi) in box.items():
        if (i,j,k) in [(1,0,0),(0,1,0)]:
            continue
        c=max(-lo,hi)
        x,y,z=i+k,j+k,i+j
        P+=c
        zz+=c*z*z
        zx+=c*z*x
        xx+=c*x*x
        xy+=c*x*y
        if (i,j,k)==(2,0,0):
            L+=max(-lo/2,3*hi/2)
        else:
            L+=c*(x+3*x*(x-1))/4
        if i+j+k<=6:
            m,m2,h,H,u,v=norms(i,j,k)
            har_P+=c*root(m2-m*m)
            har_H+=c*root(H)
            har_M+=c*root(u[2]+v[2])
            HP+=c*E(x,y,0,h)
            JP+=c*(E(x+1,y,*u[:2])+E(x,y+1,*v[:2]))
        else:
            har_P+=c
            har_H+=c*z*z
            har_M+=c*z*root(x*x+y*y)
            HP+=c*z*z
            JP+=c*z*(x+y)
    scale=((1+err)/(1-err))**2*exp_bound(2*P)
    beta=scale*(C*har_P+root(2*exp_bound(A))*err/(3*(1-err)))
    # A(z) >= 1/(4 Z(z)) + |z|^2/(48 Z(z)) in directions transverse to the tilt.
    t0=(Q(1,4)+A*A/48)/upper
    check(upper>=1+A*A/12,'lower bound monotonicity')
    show('P, Hzz, Hzx, Hxx, Hxy, L',P,zz,zx,xx,xy,L)
    show('ratio, density sd, t0',scale,beta,t0)
    show('mean costs H,J and Haar P,H,M',HP,JP,har_P,har_H,har_M)
    return zz,zx,xx,xy,L,scale,beta,t0,upper,C*har_H,C*har_M,HP,JP


def compute(eta):
    data,rho=verify(Path(__file__).with_name('coefficients.json'))
    check(all(data[(j,i,k)]==(l,h) for (i,j,k),(l,h) in data.items()),'symmetry')
    a=max(abs(x) for x in data[1,0,0])
    b,err=tilt(Q(2,3))
    check(b>=a,'linear bound order')
    tilt_check(max(a+b,2*b))
    zz,zx,xx,xy,L,scale,beta,t0,Z,H,M,HP,JP=constants(data,rho,a,b,err)
    # Intrinsic gradient spectral estimate for the hidden variables.
    w=(a+3*b)/4
    e=Q(2,5)
    pivot=1-e-w*w/(Q(7,2)-e)
    check(pivot>0 and (Q(1,2)-e)*pivot>=w*w*5/18,'rough spectral estimate')
    correction=(1-err)*(e-L)-2*err*(a+xx)
    check(correction>0,'rough margin')
    d0=1+correction/(1+err)-xy
    d=d0-eta/6
    check(d>0,'fast Hessian margin')
    op=2*a+zz+2*(a+zx)**2/d
    G=9/scale+1-eta-op
    show('hidden d0, d, op, complement gap',d0,d,op,G)
    check(G>0,'complement')
    # Mean under product exponential tilt, and rms vector fluctuation.
    U=a*(b-a)/2+2*a*a*(1-t0)/d
    W=a*root(Q(1,2))+a*a/d*root(2*(Q(1,4)+b*b/16-t0*t0-1/(24*Z)))
    mean=U+HP+2*a*JP/d+M*M/d
    sd=W+H+root(Q(2))*((1+root(Q(3)))*a+zx)*M/d
    show('leading, mean, sd0, sd, shift, cost',U,mean,sd,root(scale)*sd,beta*sd,scale*sd*sd/G)
    margin=1-eta-(mean+beta*sd+scale*sd*sd/G)
    show('eta, scalar Schur margin',eta,margin)
    D=((1+err)/(1-err))**2
    b2=2*b
    t=(2+err)*err*root(exp_bound(b2))/3
    check(t<1,'tilt correction')
    # For the unperturbed exponential, the first and third moments have
    # the same sign. Bound the centered fourth moment by the even tilt.
    cosh=up(sum(b2**(2*j)/factorial(2*j) for j in range(8))+2*b2**16/factorial(16))
    fourth=cosh/8+6*(b/2)**2*(Q(1,4)+(b/2)**2)
    variance=Q(1,4)+t*root(fourth)/(1-t)
    chi=4*variance*D/9
    show('conditional density error, fourth, variance',t,fourth,variance)
    angle=4*chi/(eta*eta+4*chi)
    show('conditional chi, angle',chi,angle)
    check(margin>0,'Poincare inequality')
    check(angle<Q(1,2),'half')
    print('certified eta',eta,'chi <=',up(chi,10**7),'HGR <=',up(angle,10**7))


if __name__=='__main__':
    compute(Q(37,50))
