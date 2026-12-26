"""Two contacts anywhere in a layer. Enclose every positive summand by integers.

Only split selection is adaptive. Any split of the v-integral is valid.
No pair coefficients, samples or finite spatial lattice sizes are input.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from pathlib import Path
import sys

from walks import BETA,TAU,XI
from charge import need,COST,joint
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'exterior'))
from sides import SCALE as S,up,down,step,tree,certify,marked


Z=Q(13,10)
GAP=Q(17,20)
ETA=Q(3,100)
Y=Q(1,200)
O={0:Q(13,200),Q(11,20):Q(1)}
F={0:Q(9,100),Q(21,100):Q(1)}
REST=Q(37,100)
DENS=64
UNTIL=160
END=DENS*UNTIL
DEPTH=32
SPLIT=4
LIMIT=224
RATE=Q(2,25)
COARSE=Q(3,5)


def multiply(*factors):
    out=Counter()
    for monomial in product(*(p.items() for p in factors)):
        c=1
        for _,m in monomial:
            c*=m
        out[sum(r for r,_ in monomial)]+=c
    return out


def free():
    """Polarize the existing cubic integral to use O F^2 at a child."""
    c=Counter(O)
    c[Q(3,4)]-=1
    c[0]-=Y
    d=Counter()
    for factor,sign in [(1,Q(1,6)),(-1,Q(1,6)),(0,-Q(1,3))]:
        p=Counter(O)
        for r,x in F.items():
            p[r]+=factor*x
        a,b=tree(p,{},Z,ETA,0)
        a.subtract(p)
        for r,x in a.items():
            c[r]+=sign*x
        for r,x in b.items():
            d[r]+=sign*x
    certify(c,d,hz=256)


def path():
    """Diagonal inverse after deleting the predecessor on a simple path."""
    tail=BETA**2/(2-12*BETA)
    need(2>12*BETA,'row')
    root=1/(2-6*BETA-3*tail)
    gains={d:BETA/(2-2*d*BETA-(d-1)*tail) for d in range(1,5)}
    need(0<root<Q(731,1000) and 0<min(gains.values())<=max(gains.values())<Q(85,1000),'paths')
    print('root and step millionths',up(root*10**6),[up(g*10**6) for g in gains.values()])
    for d,f in product(range(1,4),repeat=2):
        need(COST[d]>=REST and joint(d,f)>=2*REST,'unselected')
        need(COST[d]+COST[f]>=joint(d,f),'overlap')
        need(COST[d]>=COST[3] and COST[d]-joint(d,f)<=COST[3]-joint(3,f),'worst parent')
    return root,gains


CHILD=multiply(O,O,F)


def exp_lo(x,n=9):
    need(x>=0,'argument')
    a=v=Q(1)
    for j in range(1,n+1):
        a*=x/j
        v+=a
    return v


def tails():
    # After time and distance weights the k-step price per path is bounded
    # by 100*(1/5)^k*exp(-.08 x), before the v integral and child count.
    need(Q(3,8)*Q(731,1000)/4<Q(7,100),'uv')
    need(2/(GAP-2*TAU)<3 and 3*Q(7,100)**2<Q(1,4)**3,'scale')
    need(Q(85,1000)**2*XI**3<Q(1,5)**3,'space')
    need(REST/3-TAU>=RATE+Q(1,25),'time')
    need(50**2<400*exp_lo(Q(49,25)),'absorbed square')
    need(Z*3/4<=1 and sum(m/(p+RATE) for p,m in CHILD.items())<1,'child')
    need(COARSE==3*Q(1,5),'branching')
    far=100*COARSE**DEPTH/(1-COARSE)
    all_steps=100*COARSE/(1-COARSE)
    # Unselected term included; for large u the following bounds cover
    # the entire infinite sum over depths and all possible contact sites.
    total=1+all_steps
    sup=total/exp_lo(RATE*UNTIL,40)
    integral=total/exp_lo((RATE-TAU)*UNTIL,40)/(RATE-TAU)
    need(sup<F[0],'all lengths beyond mesh')
    print('deep paths amplitude millionths',up(10**6*far),
          'long u margin millionths',down(10**6*(F[0]-sup)))
    return far,integral


@cache
def sequence(p,hi=True):
    """Bounds on S exp(-p i/DENS), generated from one rational interval."""
    a,b=step(abs(p)/DENS)
    if p<0:
        a,b=S*S//b,-(-S*S//a)
    out=[S]
    for _ in range(max(UNTIL,LIMIT)*DENS):
        out.append(-(-out[-1]*b//S) if hi else out[-1]*a//S)
    return out


def value(p,w,hi=True):
    i=w*DENS
    need(i.denominator==1,'mesh')
    return Q(sequence(p,hi)[int(i)],S)


@cache
def prefix(w):
    """Upper bound for the integral of v exp(tau v) O^2 F on [0,w]."""
    ans=0
    for p,m in CHILD.items():
        b=p-TAU
        if b<0:
            ans+=m*w*w*value(b,w)/2
        else:
            need(b>0,'prefix')
            ans+=m*(1-(1+b*w)*value(b,w,False))/(b*b)
    return ans


@cache
def suffix(b,c,w):
    """Bound integral of (u+v+c)exp(-b v) O^2 F by X+uY."""
    x=y=0
    for p,m in CHILD.items():
        q=b+p
        need(q>0,'suffix')
        z=m*value(q,w)/q
        x+=z*(w+c+1/q)
        y+=z
    return x,y


def prices(f):
    c,cp=COST[3],COST[f]
    delta=c+cp-joint(3,f)
    s=Q(1,2) if f==3 else Q(0)
    a,b=c-TAU,cp-TAU
    a2,b2=a-s*delta,b-(1-s)*delta
    need(min(a,b,a2,b2)>0,'decay')
    tab=[]
    for i in range(SPLIT*LIMIT+1):
        w=Q(i,SPLIT)
        x,y=suffix(b,2/(GAP-2*TAU),w)
        z,t=suffix(b2,Q(0),w)
        tab.append(tuple(up(S*r) for r in (prefix(w),x,y,z,t)))
    return sequence(a),sequence(a2),tab


def cost(k,f,walk,data,u_weight):
    """Upper cost of terminating at depth k, fixed final degree f."""
    weight=(4-f)*Z/4*XI**k
    low=up(S*weight*Q(3,8)*walk)
    high=up(S*weight)
    first,second,tab=data
    costs=[]
    scale=DENS*S*S
    for j in range(END):
        u=j+1
        A=low*u*u_weight[u]
        B=high*first[j]
        C=high*second[j]
        # Comparing neighbouring certified estimates can choose a split
        # without ever assuming that the true integral is unimodal.
        def evaluate(i):
            p,x,y,z,t=tab[i]
            return p*A+(x*DENS+y*u)*B+(z*DENS+t*u)*C
        l,r=0,len(tab)-1
        while l<r:
            mid=(l+r)//2
            if evaluate(mid)<=evaluate(mid+1):
                r=mid
            else:
                l=mid+1
        best=min(evaluate(l),evaluate(0),evaluate(len(tab)-1))
        costs.append(-(-best//scale))
    return costs


def main():
    need(S>0 and DENS%SPLIT==0,'time mesh')
    need(O[0]<=F[0] and max(O)>=max(F) and O[max(O)]==F[max(F)]==1,'O<=F')
    print('cells',END,'width',Q(1,DENS),'depth below',DEPTH,'split choices',LIMIT*SPLIT+1)
    free()
    root,gain=path()
    deep,tail=tails()
    data={f:prices(f) for f in (1,2,3)}
    inc=sequence(-TAU)
    vals=[0]*END
    for k in range(DEPTH-1,0,-1):
        stop=[cost(k,f,root*gain[4]**(k-1)*gain[f],data[f],inc) for f in (1,2,3)]
        vals=[max(a,b+x,c+2*x,3*x) for a,b,c,x in zip(*stop,vals)]
    unused=sequence(REST)
    far=sequence(RATE)
    lower=sequence(max(F),False)
    base=down(S*F[0])
    fd=up(S*deep)
    area=0
    worst=2*S
    at=0
    for j,v in enumerate(vals):
        bound=unused[j]+3*v-(-fd*far[j]//S)
        margin=base+lower[j+1]-bound
        if margin<worst:
            worst=margin
            at=j
        area+=bound*inc[j+1]
    integrated=Q(area,DENS*S*S)+tail
    print('worst cell',Q(at,DENS),'bridge margin millionths',worst*10**6//S,
          'root integral thousandths',up(1000*integrated))
    need(worst>0 and integrated<9,'bridge')
    reserve=Q(41,40)
    need((Z/reserve/XI)**128>=Q(4,3)/(Y**2*ETA**5),'cycles')
    marked(10**14,4*3*3**3*9*Z*sum(F.values())**3,1/reserve,5)


if __name__=='__main__':
    main()
