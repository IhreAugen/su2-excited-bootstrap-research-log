"""Single-edge estimates, layer Schur complements and finite projection checks."""
from fractions import Fraction as Q
from math import factorial, isqrt
from itertools import product
import sys


def require(c,label):
    if not c:
        raise ArithmeticError(label)


def exp_hi(s):
    n=18
    require(0<=s<=2,'Taylor range')
    return sum(s**j/factorial(j) for j in range(n+1))+s**(n+1)/factorial(n+1)/(1-s/(n+2))


def sqrt_hi(z):
    D = 10**18
    k = isqrt((z.numerator*D*D)//z.denominator)
    a = Q(k+1,D)
    require((a-1/Q(D))**2<=z<a*a,'root')
    return a


def haar(t):
    H=3*t
    L = exp_hi(t)
    M = Q(1,4)+H**2/32
    a = M*(L-1/L)/2
    b = M*((L+1/L)/2-1)
    d = exp_hi(2*H)
    cross = (d-1)/(d+1)
    eig = (a+b+sqrt_hi((a-b)**2+4*cross**2*a*b))/2
    return exp_hi(t*H/4)*eig


def fixed(t):
    var = t/4*(1+sqrt_hi(3*(exp_hi(16*t**3/3)-1)))
    return var*(exp_hi(4*t)-1)/4


def slope(c):
    require(c<Q(1,12),'diagonal dominance')
    w = c+8*c*c/(1-4*c)
    d = 1-6*c-16*c*c/(1-4*c)
    require(d>2*w and w/d==c*(1+4*c)/(1-10*c+8*c*c),'Schur algebra')
    return w/d


def angle(c):
    k = slope(c)
    return (1-sqrt_hi(1-4*k*k)+Q(1,10**18))/(2*k)


def hi(z):
    k = (10**9*z).__ceil__()
    return f'{k//10**9}.{k%10**9:09d}'


def arithmetic():
    for t in [Q(1,20),Q(1,10),Q(1,5),Q(1,4),Q(13,50),Q(27,100),Q(3,10)]:
        for tag,f in [('Haar',haar),('fixed',fixed)]:
            c = f(t)
            if 12*c>=1:
                print('T',t,tag,'pair <=',hi(c),'not certified')
                continue
            a = angle(c)
            require(0<a<1 and a>=slope(c)*(1+a*a),'root direction')
            print('T',t,tag,'pair <=',hi(c),'one plane <=',hi(a),'b=1 <=',hi(a*a))
    for f,c,a in [(haar,Q(3,40),Q(19,50)),(fixed,Q(41,1000),Q(2,25))]:
        require(f(Q(1,4))<c and slope(c)*(1+a*a)<a and a*a<Q(1,5),'quarter')
    for t in [Q(1,40),Q(1,16),Q(3,40)]:
        e = exp_hi(2*t)
        print('T',t,'two endpoints; b=1 <=',hi(angle((e-1)/(e+1))**2))


def block_checks():
    # Independent test of the grouped angle inequality on a non-product law.
    # Conditional pair angles by directly inspecting each two-spin table.
    rng = np.random.default_rng(2026122601)
    n=6
    spin = np.array(list(product((-1,1),repeat=n)))
    largest = 0.
    for trial in range(40):
        J = np.triu(rng.uniform(-.09,.09,(n,n)),1)
        logp = np.sum((spin@J)*spin,axis=1)+spin@rng.uniform(-.5,.5,n)
        logp += rng.uniform(-.045,.045)*spin[:,:3].prod(axis=1)
        p = np.exp(logp)
        def hgr(table):
            t = table/table.sum()
            k = t/np.sqrt(np.outer(t.sum(1),t.sum(0)))
            return np.linalg.svd(k,compute_uv=False)[1]
        M = np.eye(n)
        for i in range(n):
            for j in range(i):
                tabs = np.moveaxis(p.reshape((2,)*n),(i,j),(-2,-1)).reshape(-1,2,2)
                M[i,j]=M[j,i]=-max(hgr(m) for m in tabs)
        h = rng.integers(0,3)
        m = n-h
        split = int(rng.integers(1,m))
        C = M[:m,:m]-M[:m,m:]@np.linalg.solve(M[m:,m:],M[m:,:m])
        A = np.linalg.cholesky(C[:split,:split])
        B = np.linalg.cholesky(C[split:,split:])
        bound = np.linalg.norm(np.linalg.solve(A,C[:split,split:])@np.linalg.inv(B.T),2)
        true = hgr(p.reshape(2**split,2**(m-split),-1).sum(2))
        require(true<=bound+1e-12,'grouping after elimination')
        largest = max(largest,true/bound)
    print('binary Gibbs marginal tests 40; max observed/bound %.8f'%largest)


def lattice_checks():
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parent/'paths'))
    from shape import box,shift
    for width in (3,4,5):
        n,faces,labels,modes = box(width,'flat')
        V = set(product(range(5),range(width),range(width)))
        edges = sorted({(y,a) for x in V for a in range(3) for y in (x,shift(x,a,-1))})
        ad = np.zeros((n,n))
        for _,w in faces:
            ids = [abs(i)-1 for i in w]
            ad[np.ix_(ids,ids)] += 1-np.eye(len(ids))
        require(ad.max()==1 and max(ad.sum(1))==12,'pair multiplicity')
        f = np.array([2*x[0]+int(a==0) for x,a in edges])
        for i in range(-1,10):
            for j in range(i,10):
                section = ad[np.ix_(f==i,f==j)]
                cap = (4 if i%2 else 6) if i==j else (np.sqrt(8) if j-i==1 else int(i%2==0 and j-i==2))
                require(np.linalg.norm(section,2)<=cap+1e-11, 'block spectral cap')
        # Use the actual finite cofacial adjacency and compare with the 1D majorant.
        c = Q(3,40)
        cov = np.linalg.inv(np.eye(n)-float(c)*ad)
        i,j = f==2,f==6
        A = np.linalg.cholesky(cov[np.ix_(i,i)])
        B = np.linalg.cholesky(cov[np.ix_(j,j)])
        val = np.linalg.norm(np.linalg.solve(A,cov[np.ix_(i,j)])@np.linalg.inv(B.T),2)
        require(val<float(angle(c)**2),'plane comparison')
        print('finite Gaussian comparison, width',width,'separated %.10f'%val)


if __name__=='__main__':
    arithmetic()
    if '--numerical' in sys.argv:
        import numpy as np
        block_checks()
        lattice_checks()
