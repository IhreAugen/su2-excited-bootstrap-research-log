"""Independent verification. Only the Python standard library; no generator import."""
from fractions import Fraction as F
from itertools import combinations,product
from math import ceil, factorial, isqrt
import json,sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
def need(ok, message):
    if not ok:
        raise ValueError(message)


def read_tail(V,r,N):
    vac=low=F(1)
    for n in range(1,N+2):
        cn=F(n*(n+2),4)
        vac*=4*r/cn
        if cn>4:
            low=min(F(1),4*r*low/(cn-4))
    dv,dl=1-V*vac**2,1-V*low**2
    need(dv>0 and dl>0,"separate positive denominators")
    return 2*r*V*vac/dv, (8*V*low**2+2*r*V*low)/dl


def check_interval(record):
    r,d,k = (F(record[i]) for i in ['r','d','k_upper'])
    C=record['C']
    a=F(71,420)
    t=r*F(32,3)
    need(0<k<min(d,F(1,2)) and k*(1-k)>=t,"Catalan and Neumann barriers")
    both=record['upper_included']
    need(d==1-F(2,9)*(F(301,100) if both else 3),"lambda range")
    for b,field in [(F(1,32),'coefficient_bound'),(F(1),'generic_coefficient_bound')]:
        # Series arithmetic using k=t+k^2 up to degree three, not the generator's polynomial.
        ks=[0,1,1,2]
        left=[0,b,1,2]
        inverse=[1/d]
        for index in (1,2):
            inverse.append(sum(ks[j]*inverse[index-j] for j in range(1,index+1))/d)
        initial=0
        for i in (1,2,3):
            two_end=sum(left[j]*ks[h]*inverse[i-j-h]
                        for j in range(1,i) for h in range(1,i-j+1))
            initial+=(3*ks[i]+3*two_end)*t**i
        envelope=3*k+3*(k-(1-b)*t)*k/(d-k)
        need((envelope-initial)/r**4==F(record[field]),"degree-four coefficient tail")
    H=F(record['coefficient_bound'])
    need(C>H,"uniform fourth order clearance")
    need(F(record['tau'])==3-a*r*r-C*r**4,"gap trial")
    need(F(record['B_lower'])==F(record['tau'])-16*r**4>0,"global ledger")
    need(4-8*r**4>=F(record['B_lower']),"high branch")
    need(F(record['unsigned_B_lower'])==3*(1-k)-16*r**4,"unsigned comparison")
    if both:
        need(3+C*r**4<F(301,100),"upper bracket lambda")
        need(C-H>(a+C*r*r)*F(5,9),"scalar sign bracket margin")
        need(F(record['finite_gap_upper'])==3-a*r*r+(C+2)*r**4,"upper Weyl transfer")
    # Left endpoint derivative bound on [0,3.01].
    end=F(301,100)
    u,v=F(9,2)-end,F(13,2)-end
    need(F(9,2)*(1/(u*v)+end*(1/(u*u*v)+1/(u*v*v)))<5,"|f'| bound")
    need(F(4,1)/(8-end)**2<5,"upper f' bound")


def finite(record):
    L=record['L'];V=3*L**3;r=F(record['r']);N=record['N']
    alpha=r/3
    # Independent cumulants of Haar U scalar; odd moments vanish up to degree 5.
    m=[1,0,F(V,4),0,3*F(V,4)**2 + V*(F(1,8)-3*F(1,4)**2),0]
    b=[1,alpha,alpha**2/2];db=[alpha,alpha**2]
    z=sum(x*y*m[i+j] for i,x in enumerate(b) for j,y in enumerate(b))
    kinetic=sum(3*x*y*m[i+j+2]/(i+j+1) for i,x in enumerate(db) for j,y in enumerate(db))
    mag=sum(x*y*m[i+j+1] for i,x in enumerate(b) for j,y in enumerate(b))
    U=(kinetic-r*mag)/z
    need(z==F(record['trial_norm_squared']) and U==F(record['U']),"Haar Rayleigh")
    s=V*alpha
    if record['improved']:
        # Independent envelope checks: ceil polynomial, fourth Haar moment.
        upper=F(isqrt(3*V*V-V)+1,4)
        need(upper**2>=m[4],"fourth moment square root")
        zeta=min(1,3**ceil(s)*s*alpha**2*upper/3)
    else:
        need(s<1,"Taylor one-sided regime")
        zeta=s**3/(3*(1-s))
    eps0,eps1=read_tail(V,r,N)
    nu=V*(4*alpha)**2/4
    tau=3*(1-F(32,3)*r)
    delta=r**4
    need(F(record['c'])==-nu/2 and F(record['ell_A'])==-nu,"floor")
    need(record['Lambda']==4 and record['K']==2 and N>=2 and F(record['tau'])==tau
         and F(record['delta'])==delta and F(record['zeta'])==zeta,"input")
    y=-nu+tau*(1-zeta)-delta
    sA=2*y-tau
    need(F(record['s_A'])==sA,"rank-one dual trace")
    need((eps0,eps1)==tuple(F(record[j]) for j in ['epsilon0','epsilon1']),"cutoff")
    need(max(eps0,eps1)<=r**4,"finite tail tolerance")
    d0=U+nu+eps0
    qlow,qhigh=sA-2*U-eps0-eps1,4-2*d0
    need(all(F(record[k])==v for k,v in [('low',qlow),('high',qhigh),('d0',d0),('B',min(qlow,qhigh))]),"finite B")


def plan(z):
    V=3*z['L']**3;r=F(z['r']);rho=128*r/3
    eta=r**4;m,K,N=z['m'],z['K'],z['N'];p=16*r/(1-rho)
    need(F(z['eta'])==eta and m>=3 and V*p*rho**m<=eta,"total residual")
    u=ceil(V*p)
    need(K>=6*u+16 and F(2)**(2*u-K)<=eta and F(2)**(2+2*u-2*K)<=eta,"trial")
    ep=read_tail(V,r,z['N_tail'])
    need(ep==(F(z['eps0_tail_ceiling']),F(z['eps1_tail_ceiling'])) and max(ep)<=eta,"plan tail")
    need(N==max(m*K,z['N_tail']),"window includes trial")


def geometry(L):
    def step(x,i):
        return tuple((v+(j==i))%L for j,v in enumerate(x))
    def edge(x,i):
        return 3*(x[0]+L*(x[1]+L*x[2]))+i
    faces=[]
    for x in product(range(L),repeat=3):
        for a,b in combinations(range(3),2):
            faces.append(sum(1<<e for e in (edge(x,a),edge(x,b),edge(step(x,a),b),edge(step(x,b),a))))
    seen={u^v for u,v in combinations(faces,2)}
    degree={sum((u & v)!=0 for v in faces)-1 for u in faces}
    n=len(faces)
    need(degree=={12} and len(seen)==n*(n-1)//2,"periodic face pairs")
    # Rebuild bare shell row from original Hilbert amplitudes, compare with drift Schur.
    shared=F(1,16)/(3-F(9,2))+F(3,16)/(3-F(13,2))
    bare=F(1,12)-F(1,20)+12*shared-F(n-13,12)+F(n,12)+12*(F(1,12)+shared)
    c=F(27,64)/(F(9,2)-3)-F(39,64)/(F(13,2)-3)
    ref=(F(1,4)+F(4,5)-24*c)/9
    need(bare==ref==-F(71,420),"two second order builds")
    print("periodic",L,"faces",n,"pair signatures",len(seen),"bare and transformed",ref)


def validate(doc):
    need(len(doc['intervals'])==4 and len(doc['plans'])==9 and len(doc['finite'])==9,"record counts")
    need([(F(z['r']),z['C'],z['upper_included']) for z in doc['intervals']]==
         [(F(1,5000),975000,True),(F(1,200),1270000,True),(F(1,100),1840000,False),(F(1,64),3820000,False)],"published intervals")
    need(all(z['L']>=6 and F(z['r'])>0 for z in doc['finite']+doc['plans']),"physical parameters")
    for x in doc['intervals']: check_interval(x)
    for x in doc['finite']: finite(x)
    for x in doc['plans']: plan(x)
    z=doc['local_probe'];r=F(z['r']);x=4*r/(3-4*r);w=x*(1+x);m=(1-x*x)/4-r*x
    v=m-w*w
    for key,value in [('m_floor',m),('var_floor',v),('R',(1-m)/v),('mass_at_3_01',v-(1-m)/F(301,100)),('mass_at_4',v-(1-m)/4)]:
        need(F(z[key])==value,"local spectral measure")


if __name__=="__main__":
    data=json.loads((Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'data'/'certificates.json').read_text())
    validate(data)
    for L in [6,7]: geometry(L)
    import copy
    for group,key,new in [('finite','U',0),('finite','N',2),('finite','s_A',3),
                          ('plans','N',1),('intervals','C',1),('intervals','k_upper','1/2'),
                          ('intervals','finite_gap_upper',3),('finite','B',4)]:
        bad=copy.deepcopy(data);bad[group][0][key]=new
        try: validate(bad)
        except ValueError: pass
        else: raise ValueError('fault was accepted: '+str((group,key)))
    print("PASS: 4 interval rows, 9 finite dual witnesses, 9 volume plans, local probe; 8 injected faults rejected")
