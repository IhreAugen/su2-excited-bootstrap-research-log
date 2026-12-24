"""Independent SU(2) Wilson-loop momentum Ritz prototype; no repository dependencies.
Run: OPENBLAS_NUM_THREADS=1 python su2_momentum.py
Dependencies: numpy, scipy. Exact checks use fractions from the standard library.
All energies are H/kappa, Casimir j(j+1). No interacting 3D vacuum SDP is assumed.
"""
from itertools import product
from fractions import Fraction as Q
from math import comb, isqrt
from collections import defaultdict
import numpy as np
from scipy.linalg import eigh, qr, solve_triangular
from scipy.special import roots_legendre

# Signed link (basepoint, axis, sign); coordinate arithmetic on torus.
def add(x, axis, n, L):
    y=list(x); y[axis]=(y[axis]+n)%L; return tuple(y)
def loop(x, a, b, L):
    return [(x,a,1),(add(x,a,1,L),b,1),(add(x,b,1,L),a,-1),(x,b,-1)]
def inv(path): return [(x,a,-s) for x,a,s in path[::-1]]
def common_join(p,q):
    """Return one joined word per common-edge occurrence for simple loops."""
    out=[]
    for i,(x,a,s) in enumerate(p):
        for j,(y,b,t) in enumerate(q):
            if (x,a)!=(y,b): continue
            pp=p[i:]+p[:i]; qq=q[j:]+q[:j]
            if s!=t: qq=inv(qq); qq=qq[-1:]+qq[:-1]
            assert pp[0]==qq[0]
            out.append(pp[1:]+inv(qq[1:]))
    return out

def qmul(a,b):
    # U=a0 I + i a.sigma; vector cross term has minus sign.
    return np.r_[a[0]*b[0]-a[1:]@b[1:],a[0]*b[1:]+b[0]*a[1:]-np.cross(a[1:],b[1:])]
def qinv(a): return a*np.array([1,-1,-1,-1])
def hol(path,U):
    v=np.array([1.,0,0,0])
    for x,a,s in path:
        u=U[x,a]; v=qmul(v,u if s==1 else qinv(u))
    return v

def geometry(L):
    assert L>=3
    xs=list(product(range(L),repeat=3)); ori=[(0,1),(0,2),(1,2)]; origin=(0,0,0)
    A=np.zeros((L,L,L,3,3),int)
    joins={}
    for d in xs:
        for i,(a,b) in enumerate(ori):
            for j,(c,e) in enumerate(ori):
                if d==origin and i==j: continue
                paths=common_join(loop(origin,a,b,L),loop(d,c,e,L))
                if paths: A[d+(i,j)]=len(paths); joins[d,i,j]=paths
    return xs,ori,A,joins

def fourier(kernel):
    """K[d,i,j]=<F_i(0),F_j(d)>; F_i(k)=sum_x exp(-ik.x)F_i(x)/sqrt(V)."""
    return np.fft.fftn(kernel,axes=(0,1,2))
def ritz(S,D,tol=1e-10):
    S=(S+S.conj().T)/2; D=(D+D.conj().T)/2
    vals,U=eigh(S)
    if vals[0]<-tol: raise ValueError('non-PSD covariance')
    if not np.any(vals>tol): return np.array([]),np.empty((len(S),0))
    # Exact null modes should be removed; numerical cutoff is not a certificate.
    B=U[:,vals>tol]/np.sqrt(vals[vals>tol]); e,v=eigh(B.conj().T@D@B)
    return e,B@v

def plaquette_kernels(mean, raw, joined, A):
    """Input true translational moments or exploratory estimates.
    mean[i], raw[d,i,j]=<W_i(0)W_j(d)>, joined[d,i,j]=sum_e <W_join_e>.
    A counts shared edges for distinct loops. Returns S,D in real space.
    """
    S=raw-np.outer(mean,mean); D=(joined-A*raw)/4
    for i in range(len(mean)): D[0,0,0,i,i]=1-raw[0,0,0,i,i]
    return S,D

def test_geometry():
    L=6; xs,ori,A,joins=geometry(L)
    assert np.all(A.sum(axis=(0,1,2,4))==12)
    assert np.all(A<=1)
    rng=np.random.default_rng(312); U={}
    for x in xs:
        for a in range(3):
            v=rng.normal(size=4); U[x,a]=v/np.linalg.norm(v)
    maxerr=0.; t=1e-5; p0=(0,0,0)
    for (d,i,j),paths in joins.items():
        p=loop(p0,*ori[i],L); q=loop(d,*ori[j],L)
        e=next(iter({(x,a) for x,a,s in p}&{(x,a) for x,a,s in q})); old=U[e].copy()
        def grad(path):
            g=[]
            for k in range(3):
                z=np.zeros(4); z[0]=np.cos(t/2); z[k+1]=np.sin(t/2)
                U[e]=qmul(z,old); plus=hol(path,U)[0]
                U[e]=qmul(qinv(z),old); minus=hol(path,U)[0]; U[e]=old
                g.append((plus-minus)/(2*t))
            return np.array(g)
        target=(hol(paths[0],U)[0]-hol(p,U)[0]*hol(q,U)[0])/4
        maxerr=max(maxerr,abs(grad(p)@grad(q)-target))
    # Three shared edges between one plaquette and the joined rectangle.
    p=loop(p0,0,1,L); q=loop((1,0,0),0,1,L); rect=common_join(p,q)[0]
    def gradients(path,edge):
        old=U[edge].copy(); g=[]
        for k in range(3):
            z=np.zeros(4); z[0]=np.cos(t/2); z[k+1]=np.sin(t/2)
            U[edge]=qmul(z,old); plus=hol(path,U)[0]
            U[edge]=qmul(qinv(z),old); minus=hol(path,U)[0]; U[edge]=old
            g.append((plus-minus)/(2*t))
        return np.array(g)
    for f,g,other in [(p,rect,q),(q,rect,p)]:
        edges={(x,a) for x,a,s in f}&{(x,a) for x,a,s in g}
        assert len(edges)==3
        actual=sum(gradients(f,e)@gradients(g,e) for e in edges)
        target=.75*(hol(other,U)[0]-hol(f,U)[0]*hol(g,U)[0])
        maxerr=max(maxerr,abs(actual-target))
    assert maxerr<1e-9
    raw=np.zeros_like(A,dtype=float); raw[0,0,0]=np.eye(3)/4
    S,D=plaquette_kernels(np.zeros(3),raw,np.zeros_like(raw),A)
    assert np.allclose(fourier(S),np.eye(3)/4) and np.allclose(fourier(D),3*np.eye(3)/4)
    # Independent real-space convolution test for complex Fourier convention.
    L0=3; x0,o0,A0,j0=geometry(L0); K=np.zeros_like(A0,dtype=float)
    for d in x0: K[d]=rng.normal(size=(3,3))
    for d in x0:
        dm=tuple(-np.array(d)%L0); k=(K[d]+K[dm].T)/2; K[d]=k; K[dm]=k.T
    full=np.block([[K[tuple((np.array(y)-x)%L0)] for y in x0] for x in x0])
    n=np.array([1,2,0]); v=rng.normal(size=3)+1j*rng.normal(size=3)
    wave=np.concatenate([np.exp(-2j*np.pi*n@x/L0)*v/np.sqrt(len(x0)) for x in x0])
    target=np.concatenate([np.exp(-2j*np.pi*n@x/L0)*(fourier(K)[tuple(n)]@v)/np.sqrt(len(x0)) for x in x0])
    ferr=np.max(abs(full@wave-target)); assert ferr<1e-10
    print(f'3D geometry: {len(joins)} oriented neighbors of 3 origin plaquettes; gradient max error {maxerr:.3g}; Fourier residual {ferr:.3g}; all free blocks = 3')
    # Degenerate perturbation coefficient for the exact low band, not an SDP bound.
    adj=fourier(A); diag=Q(7,60)-Q(12,84)
    print('exact low-band r^2 coefficients (finite-volume perturbation):')
    for label,n in [('Gamma',(0,0,0)),('X',(L//2,0,0)),('M',(L//2,L//2,0)),('R',(L//2,)*3)]:
        E=eigh(float(diag)*np.eye(3)-adj[n]/84,eigvals_only=True)
        print(f'  {label}: '+', '.join(f'{x:.9f}' for x in E))
    assert abs(eigh(float(diag)*np.eye(3)-adj[0,0,0]/84,eigvals_only=True)[0]-float(Q(-71,420)))<1e-12

# Open two adjacent plaquettes. Maximal-tree gauge fixing gives two independent Haar
# SU(2) matrices A,B with residual simultaneous conjugation. x,y,z=tr(A),tr(B),tr(AB^-1) /2.
# Gamma diagonal: 1-x^2,1-y^2,3/2*(1-z^2); offdiag: (z-xy)/4,3(y-xz)/4,3(x-yz)/4.
def basis(N): return [(i,j,k) for i in range(N+1) for j in range(N+1-i) for k in range(N+1-i-j)]
def quad(n):
    j=np.arange(1,n+1); v=np.cos(np.pi*j/(n+1)); w=2*np.sin(np.pi*j/(n+1))**2/(n+1)
    t,wt=roots_legendre(n); x,y,t=np.meshgrid(v,v,t,indexing='ij'); W=(w[:,None,None]*w[None,:,None]*wt[None,None,:]/2).ravel()
    z=x*y+np.sqrt((1-x*x)*(1-y*y))*t
    return np.array([x.ravel(),y.ravel(),z.ravel()]),W

def eval_basis(X,exps):
    P=np.column_stack([np.prod(X.T**np.array(e),axis=1) for e in exps]); der=[]
    for a in range(3):
        der.append(np.column_stack([e[a]*np.prod(X.T**(np.array(e)-np.eye(3,dtype=int)[a]),axis=1) if e[a] else np.zeros(X.shape[1]) for e in exps]))
    return P,der

def gamma(X):
    x,y,z=X; G=np.zeros((3,3,len(x)))
    G[0,0]=1-x*x; G[1,1]=1-y*y; G[2,2]=1.5*(1-z*z)
    G[0,1]=G[1,0]=(z-x*y)/4; G[0,2]=G[2,0]=.75*(y-x*z); G[1,2]=G[2,1]=.75*(x-y*z)
    return G

def model(N,r):
    # Quadrature integrates the polynomials exactly in exact arithmetic (odd t cancels).
    X,w=quad(N+4); P,der=eval_basis(X,basis(N)); G=gamma(X); sw=np.sqrt(w)
    O,R=qr(sw[:,None]*P,mode='economic'); T=solve_triangular(R,np.eye(len(R)))
    d=[(sw[:,None]*m)@T for m in der]; H=O.T@((-r*(X[0]+X[1]))[:,None]*O)
    for i,j in product(range(3),repeat=2): H+=d[i].T@(G[i,j,:,None]*d[j])
    # Independently diagonalize even/odd exchange subspaces (orthogonal involution).
    ex=basis(N); ids={e:i for i,e in enumerate(ex)}; perm=[ids[j,i,k] for i,j,k in ex]
    J=R@T[perm,:]; J=(J+J.T)/2; ev,U=eigh(J); assert np.max(abs(abs(ev)-1))<1e-6
    assert np.linalg.norm(H@J-J@H)<1e-4
    even=U[:,ev>0]; odd=U[:,ev<0]; ee,ve=eigh(even.T@H@even); eo=eigh(odd.T@H@odd,eigvals_only=True)
    psi=O@even@ve[:,0]; prob=psi**2; x,y,z=X
    S=[]; D=[]
    for sign in [1,-1]:
        a=x+sign*y; S.append(prob@(a*a)-(prob@a)**2)
        D.append(prob@(G[0,0]+G[1,1]+2*sign*G[0,1]))
    # Enlarged local operator family, using the same approximate ground.
    ops,derops=eval_basis(X,[(1,0,0),(0,1,0),(0,0,1),(2,0,0),(0,2,0),(1,1,0)])
    C=ops-prob@ops; SS=C.T@(prob[:,None]*C); DD=np.zeros_like(SS)
    for i,j in product(range(3),repeat=2): DD+=derops[i].T@((prob*G[i,j])[:,None]*derops[j])
    plusbasis=np.array([[1,0,0,0],[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,1,0],[0,0,0,1]])
    minusbasis=np.array([[1,0],[-1,0],[0,0],[0,1],[0,-1],[0,0]])
    evs=[]
    for B in (plusbasis,minusbasis): evs.append(ritz(B.T@SS@B,B.T@DD@B)[0][0])
    # Fixed first-order improved trial, predicted by perturbation theory.
    vplus=np.array([2,2,8*r/21,-4*r/15,-4*r/15,-4*r/21]); vminus=np.array([2,-2,0,-4*r/15,4*r/15,0]); fixed=[v@DD@v/(v@SS@v) for v in (vplus,vminus)]
    assert np.all(np.array(evs)<=np.array(D)/S+1e-10)
    return np.array([ee[1]-ee[0],eo[0]-ee[0]]),np.array(D)/S,T@even@ve[:,0],ee[0],np.array(evs),np.array(fixed)

# Rational polynomial arithmetic, for actual certificates on the OPEN TWO-PLAQUETTE model.
Z=(0,0,0); Xp={(1,0,0):Q(1)}; Yp={(0,1,0):Q(1)}; Zp={(0,0,1):Q(1)}; one={Z:Q(1)}
def plus(*p):
    d=defaultdict(Q)
    for t in p:
        for e,c in t.items(): d[e]+=c
    return {e:c for e,c in d.items() if c}
def scale(p,s): return {e:c*s for e,c in p.items() if c*s}
def mul(p,q):
    d=defaultdict(Q)
    for e,c in p.items():
        for f,b in q.items(): d[tuple(a+t for a,t in zip(e,f))]+=c*b
    return {e:c for e,c in d.items() if c}
def diff(p,a):
    d={}
    for e,c in p.items():
        if e[a]: f=list(e); f[a]-=1; d[tuple(f)]=c*e[a]
    return d
from functools import lru_cache
@lru_cache(None)
def m1(i): return Q(comb(i,i//2),4**(i//2)*(i//2+1)) if i%2==0 else Q(0)
@lru_cache(None)
def m2(i,k): return sum(((-1)**h*comb(k,h)*m1(i+2*h) for h in range(k+1)),Q(0))
@lru_cache(None)
def moment(e):
    i,j,k=e
    return sum((Q(comb(k,2*h),2*h+1)*m2(i+k-2*h,h)*m2(j+k-2*h,h) for h in range(k//2+1)),Q(0))
def integ(p): return sum((c*moment(e) for e,c in p.items()),Q(0))
Pvars=[Xp,Yp,Zp]; GP=[[None]*3 for _ in range(3)]
for i in range(3): GP[i][i]=scale(plus(one,scale(mul(Pvars[i],Pvars[i]),-1)),[Q(1),Q(1),Q(3,2)][i])
for i,j,k,c in [(0,1,2,Q(1,4)),(0,2,1,Q(3,4)),(1,2,0,Q(3,4))]: GP[i][j]=GP[j][i]=scale(plus(Pvars[k],scale(mul(Pvars[i],Pvars[j]),-1)),c)
def applyH(p,r):
    t=scale(mul(plus(Xp,Yp),p),-r)
    for i in range(3):
        t=plus(t,scale(mul(Pvars[i],diff(p,i)),[Q(3),Q(3),Q(9,2)][i]))
        for j in range(3): t=plus(t,scale(mul(GP[i][j],diff(diff(p,i),j)),-1))
    return t

def sqrt_upper(x,den=10**12):
    if x<0: raise ValueError('negative')
    n=isqrt((x.numerator*den**2)//x.denominator)
    if Q(n*n,den**2)<x: n+=1
    return Q(n,den)
def certify(N,r,coeff):
    # Arbitrary rational trial polynomial; numerical solve is only a coefficient generator.
    P={e:Q(round(float(c)*10**10),10**10) for e,c in zip(basis(N),coeff)}
    norm=integ(mul(P,P)); HP=applyH(P,r); rho=integ(mul(P,HP))/norm
    residual=plus(HP,scale(P,-rho)); delta2=integ(mul(residual,residual))/norm
    # min-max: E1 >= 3-2|r| for the open graph; rho < this threshold.
    gap=3-2*abs(r)-rho; assert gap>0
    eta=sqrt_upper(delta2)/gap  # upper bound on sine of angle to exact ground
    assert eta<1
    def avg(p): return integ(mul(mul(P,P),p))/norm
    results=[]
    for sign in [1,-1]:
        a=plus(Xp,scale(Yp,sign)); aa=mul(a,a); g=plus(GP[0][0],GP[1][1],scale(GP[0][1],2*sign))
        # |<O>_trial-<O>_ground| <= 2||O|| eta. Norm bounds 2,4,5/2.
        # Exact even ground has <x-y>=0; do not rely on numerical symmetry.
        meanmax=abs(avg(a))+4*eta if sign==1 else Q(0)
        slo=avg(aa)-8*eta-meanmax**2; dhi=avg(g)+5*eta
        assert slo>0
        results.append(dhi/slo)
    # Also certify the fixed enriched trial (not the floating optimal Ritz vector).
    enriched=[]
    for sign in [1,-1]:
        a=plus(scale(plus(Xp,scale(Yp,sign)),2),scale(plus(mul(Xp,Xp),scale(mul(Yp,Yp),sign)),-4*r/15))
        if sign==1: a=plus(a,scale(Zp,8*r/21),scale(mul(Xp,Yp),-4*r/21))
        g={}
        for i,j in product(range(3),repeat=2): g=plus(g,mul(mul(diff(a,i),GP[i][j]),diff(a,j)))
        anorm=sum(map(abs,a.values())); gnorm=sum(map(abs,g.values()))
        meanmax=abs(avg(a))+2*anorm*eta if sign==1 else Q(0)
        slo=avg(mul(a,a))-2*anorm**2*eta-meanmax**2; dhi=avg(g)+2*gnorm*eta
        assert slo>0
        enriched.append(dhi/slo)
    return eta,results,enriched

def main():
    test_geometry()
    print('open two plaquettes: even/odd relative Ritz spectrum, vacuum-moment quotient, certified quotient upper bounds')
    for r in [0.,.05,.1,.5,1.]:
        for N in [4,7]:
            exactish,variational,c,E0,enriched,fixed=model(N,r)
            print(f'  r={r:g} N={N} E0={E0:.10f} sector ED={exactish} plaquette={variational} enriched={enriched} fixed={fixed}')
        eta,cert,cert_enriched=certify(N,Q(str(r)),c)
        rounded=[float(Q(-(-v.numerator*10**9//v.denominator),10**9)) for v in cert]
        rounded_enriched=[float(Q(-(-v.numerator*10**9//v.denominator),10**9)) for v in cert_enriched]
        print(f'    rational residual angle <= {float(eta):.3g}; certified upper (rounded UP) {rounded}; fixed enriched certified {rounded_enriched}')
    # Check the predicted r^2 splitting against independently diagonalized model.
    E,V,c,e0,enriched,fixed=model(7,.02); coeff=(E-3)/.02**2; vc=(V-3)/.02**2
    assert np.allclose(coeff,[float(Q(7,60)-Q(2,84)),float(Q(7,60))],atol=5e-5)
    assert np.allclose(vc,[5/36,5/36],atol=5e-5)
    assert np.allclose((enriched-3)/.02**2,coeff,atol=5e-5)
    assert np.allclose((fixed-3)/.02**2,coeff,atol=5e-5)
    print('  small-r coefficients exactish even/odd:',coeff,'plaquette:',vc,'enriched:',(enriched-3)/.02**2,'fixed:',(fixed-3)/.02**2)
if __name__=='__main__': main()
