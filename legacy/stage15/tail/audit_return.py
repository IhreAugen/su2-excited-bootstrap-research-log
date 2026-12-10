"""Independent finite-graph and generating-function checks for the new drift return.

The infinite classes with at least seven supported edges are bounded symbolically.
Here we enumerate simple no-leaf connected graphs of up to six edges, fixed root,
and derive support overlaps directly; an independent power-series inversion and
bisection check the shipped fractions. No imported proof generator.
"""
import argparse,json,itertools
from functools import lru_cache
from math import comb,ceil
from fractions import Fraction as F
from pathlib import Path

def require(ok,why):
    if not ok:raise ValueError(why)

def add(x,y):return tuple(a+b for a,b in zip(x,y))
AX=((1,0,0),(0,1,0),(0,0,1))
DEL=AX+tuple(tuple(-b for b in a) for a in AX)
def edge(x,y):return tuple(sorted((x,y)))
def square(x,i,j):
    y,z=add(x,AX[i]),add(x,AX[j]);v=add(y,AX[j])
    return frozenset((edge(x,y),edge(y,v),edge(v,z),edge(z,x)))
def potential_squares(E):
    for x,y in E:
        for v in (x,y):
            for i,j in itertools.combinations(range(3),2):
                for e,f in itertools.product([0,1],repeat=2):
                    anchor=tuple(v[k]-e*AX[i][k]-f*AX[j][k] for k in range(3))
                    yield square(anchor,i,j)

def small_geometries():
    # A connected edge set can be built by adding an incident edge. At size 4..6
    # every disconnected nonempty no-leaf set has at least 2*4>6 edges.
    R=(0,0,0);root=edge(R,AX[0]);layer={frozenset([root])};summary={}
    for m in range(2,7):
        other=set()
        for E in layer:
            vertices=set(itertools.chain.from_iterable(E))
            for x in vertices:
                for a in DEL:
                    e=edge(x,add(x,a))
                    if e not in E:other.add(E|{e})
        layer=other
        if m<4:continue
        accepted=[]
        for E in layer:
            vertices=list(itertools.chain.from_iterable(E))
            if any(vertices.count(x)<2 for x in set(vertices)):continue
            P=set(potential_squares(E))
            accepted.append((max((len(E&p) for p in P),default=0),max((len(E&p) for p in P if p!=E),default=0)))
        summary[m]={'no_leaf_count':len(accepted),'max_overlap':max((a for a,b in accepted),default=0),
                    'excluding_identical':max((b for a,b in accepted),default=0)}
    require(summary[4]['no_leaf_count']==4 and summary[4]['excluding_identical']==1,'square class')
    require(summary[5]['no_leaf_count']==0,'five-edge class')
    require(summary[6]['no_leaf_count'] and summary[6]['max_overlap']==3,'six-edge class')
    return summary

@lru_cache()
def series(d,n,a=F(1,9),b=F(1,32)):
    h=F(83,128);s=F(27,64)
    K=[F(0)]+[sum(F(comb(2*l-2,l-1),l)*comb(l,j-l)*(-h)**(j-l)
           for l in range((j+1)//2,j+1)) for j in range(1,n+1)]
    A=[F(0),b]+[a*k for k in K[2:]];D=K[:];D[1]=s
    def conv(x,y):
        return [sum(x[i]*y[j-i] for i in range(j+1)) for j in range(n+1)]
    kernel=conv(A,D)
    # Long division for V(d-k)=k(d-k)/4 + 3 A D.
    kk=conv(K,K)
    rhs=[(x*d-y)/4+3*z for x,y,z in zip(K,kk,kernel)]
    W=[F(0)]
    for j in range(1,n+1):W.append((rhs[j]+sum(W[i]*K[j-i] for i in range(1,j)))/d)
    require(min(W)>=0,'positive coefficients')
    return W

def audit(row):
    # Constants valid for every high/high Fourier pair and the fundamental component.
    energy_factor=2/F(9,2)-3/F(9,2)**2
    require(energy_factor==F(8,27),'energy factor')
    require(8*energy_factor*2/64==F(2,27),'six edges bound')
    require((8*energy_factor*F(7,3))**2<=F(2,27)**2*128*64,'all large supports')
    require(8*energy_factor*F(4,3)/64<=F(2,27),'single face high')
    require(F(1,48)<=F(2,27) and F(2,27)*F(3,2)==F(1,9),'low component')
    a=F(row['return_norm_higher']);b=F(row.get('return_norm_first','1/32'))
    require((a,b) in {(F(1,9),F(1,32)),(F(1,12),F(1,32)),(F(1,12),F(1,64))},'supported return constants')
    r=F(row['r']);star=F(row['anchor']);require(0<r<=star<=F(row.get('momentum_cap','1/2500'))<=F(1,1800),'range')
    cap=F(3001,1000);d=1-2*cap/9;tz=F(16,3)*star
    x=tz-F(83,128)*tz**2;lo,hi=F(0),F(1,2)
    for _ in range(256):
        mid=(lo+hi)/2
        if mid*(1-mid)<=x:lo=mid
        else:hi=mid
    require(tz<=hi<d and hi*(1-hi)>=x,'bisection')
    v=hi/4+3*(b*tz+a*(hi-tz))*(hi-F(37,64)*tz)/(d-hi)
    coeff=series(d,45,a,b)
    remainder=(v-sum(coeff[i]*tz**i for i in range(1,46) if i%2 or i in (2,4)))/star**6
    d4=4*series(1-2*(cap+F(1,4))/9,4,a,b)[4]*F(16,3)**4
    require(ceil(remainder)==row['tail_C6_ceiling'] and ceil(d4)==row['s4_derivative_ceiling'],'generator ceilings')
    e2=-F(71,420);e4=-F(12097402853,63567504000);C=row['C6']
    df=(F(4,25)-F(81,8)/F(3,2)**2+F(117,8)/F(7,2)**2)/9
    require(e4-e2*df==F(row['s4_at3']),'scalar fourth')
    j=abs(e2)+abs(e4)*star**2+C*star**4
    cost=remainder+d4*j+abs(df)*(abs(e4)+C*star**2)+100*j*j
    require(C>cost and F(row['strict_surplus_over_r6'])>1 and C-cost>1,'uniform scalar signs, strict floor one')
    eta=r**6/64;center=3+e2*r*r+e4*r**4
    lower=center-C*r**6-16*eta;upper=center+C*r**6
    require(F(row['lower_KyFan'])==lower and F(row['upper'])==upper and F(row['width'])==upper-lower,'rational bracket')
    require(F(row['upper_ceil_20dp'])>=upper and F(row['lower_floor_20dp'])<=lower,'rounded outward')
    require(upper<3+e2*r*r,'fourth shift is resolved')
    # Independent all-L sign transfer with the conservative bound J<3.
    R=row['all_periods'];n=R['n'];L=R['L0']; a=F(60)*r
    require(6*F(1733,1000)*a**(n+1)<r**6/640 and L>4*n+12,'periodic tail')
    rec=row['first_member'];edges=3*L**3;rho=128*r/3;pm=16*r/(1-rho)
    require(rec['L']==L and rec['m']>=n and edges*pm*rho**rec['m']<=eta,'total energy')
    k=rec['J'];s=ceil(edges*pm)
    require(k>=6*s+16 and F(2)**(2*s-k)<=eta and F(2)**(2+2*s-2*k)<=eta,'polynomial')
    require(rec['N']>=rec['N_tail'] and rec['N']>=rec['m']*k and rec['Lambda']==4,'window')
    F0,t=F(1),F(1)
    for a0 in range(1,rec['N_tail']+2):
        ch=F(a0*(a0+2),4);F0*=4*r/ch
        if ch>4:t=min(1,t*4*r/(ch-4))
    require(edges*max(t*t,F0*F0)<1,'both tail denominators')
    require(2*r*edges*F0/(1-edges*F0*F0)==F(rec['eps0_ceiling'])<=eta and
      (8*edges*t*t+2*r*edges*t)/(1-edges*t*t)==F(rec['eps1_ceiling'])<=eta,'truncation budgets')

def main():
    p=argparse.ArgumentParser();p.add_argument('row',nargs='?',default=str(Path(__file__).with_name('r2500.json')))
    args=p.parse_args();row=json.load(open(args.row));audit(row);num=0
    for key in ('C6','lower_KyFan','upper','s4_at3','width','tail_C6_ceiling','s4_derivative_ceiling'):
        try:audit(dict(row,**{key:0}))
        except (ValueError,ArithmeticError):num+=1
        else:raise ValueError('accepted mutation '+key)
    print(json.dumps(dict(status='verified',exact_perturbation_comparisons=num,finite_geometry=small_geometries(),
                sixth_bound=row['C6'],higher_return_norm=row['return_norm_higher'],all_L0=row['all_periods']['L0']),indent=2))
if __name__=='__main__':main()
