"""Equal endpoints in the free rotor. Floating quadrature, not interval bounds."""
from itertools import product
from math import cosh, exp, fsum, log, log1p, pi, sin, sqrt


def require(ok):
    if not ok:
        raise ArithmeticError('free bridge quadrature')


def table(H,points,degree):
    # Gauss quadrature for probability Haar in the radial variable.
    modes=[(l,(l+1)*exp(-H*l*(l+2)/4)) for l in range(degree+1)]
    for j in range(1,points+1):
        a=pi*j/(points+1)
        w=2*sin(a)**2/(points+1)
        even=fsum(c*sin((l+1)*a)/sin(a) for l,c in modes if l%2==0)
        odd=fsum(c*sin((l+1)*a)/sin(a) for l,c in modes if l%2==1)
        require(even>abs(odd))
        yield w,even,odd


def direct(n,grid):
    # Explicit product on a tiny grid, bypasses the Fourier identity.
    normalizer=fsum(w*(e+o)**2 for w,e,o in grid)
    terms=[]
    for xs in product(grid,repeat=n):
        p=q=1
        for w,e,o in xs:
            p*=w*(e+o)**2
            q*=w*(e-o)**2
        terms.append(2*p*q/(p+q))
    return fsum(terms)/normalizer**n


def spectral(n,grid,subdivisions=20,cut=32):
    # Sum small deficits directly, including 1-cos and 1-affinity.
    mass=fsum(w*(e*e+o*o) for w,e,o in grid)
    loss=fsum(2*w*o*o for w,e,o in grid)/mass
    affinity=exp(n*log1p(-loss))
    tilted=[(w*(e*e-o*o)/(mass*(1-loss)),log1p(2*o/(e-o)))
            for w,e,o in grid]
    def term(t):
        delta=fsum(2*p*sin(t*ell/2)**2 for p,ell in tilted)
        value=(exp(n*log1p(-delta)) if delta<1 else (1-delta)**n)
        return value/cosh(pi*t/2)
    integral=(0.5+fsum(term(j/subdivisions) for j in
                       range(1,subdivisions*cut))+0.5*term(cut))/subdivisions
    return affinity*integral


def main():
    grid=list(table(4,18,10))
    for n in range(1,4):
        err=abs(direct(n,grid)-spectral(n,grid))
        require(err<1.e-11)
    print('direct product vs Fourier n=1,2,3 within 1e-11')
    print('L H equal-end-LD leading-LD')
    drift=[]
    for L in (16,32,128,512,2048,8192,32768,131072,524288):
        n=L*L
        B=(log(L)-log(log(L))/2)/8
        H=2*log(n/B)/3
        coarse=L*spectral(n,list(table(H,32,10)),10,24)
        fine=L*spectral(n,list(table(H,64,16)),20,32)
        drift.append(abs(fine-coarse))
        print(L,'%.6f %.6f %.6f'%(H,fine,L*sqrt(pi/(32*B))*exp(-8*B)))
    require(max(drift)<1.e-7)
    print('grid/degrees/cutoff absolute differences in L*D below 1e-7')
    print('asymptotic target %.6f'%(sqrt(pi)/2))


if __name__=='__main__':
    main()
