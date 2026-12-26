"""All four sides may touch a background, with the two-contact rule per component.

Use an independent common majorant at ordinary and occupied positions.
The interval split and the finite path dynamic program follow partners.py.
"""
from collections import Counter
from functools import cache
from fractions import Fraction as Q
from itertools import product

from charge import COST,need
from two_charges import REST,FLOOR
from partners import (path,exp_lo,sequence,cost,value,DEPTH,DENS,END,LIMIT,SPLIT,
                      UNTIL,S,TAU,XI,Z,ETA,Y,GAP,RATE,COARSE)
from sides import tree,up,down,marked

CONST=Q(1,25)
POWER=Q(73,200)
CUBIC=Q(29,2000)
RATE3=Q(51,100)
LARGE=Q(9,50)
TERMS=((Q(0),0,CONST),(POWER,0,Q(1)),(RATE3,3,CUBIC))


def cube():
    a=Counter()
    for (p,i,c),(q,j,d),(r,k,e) in product(TERMS,repeat=3):
        a[p+q+r,i+j+k]+=c*d*e
    return a


CHILD=cube()


def ordinary():
    """Use a positive two-term envelope only on the child, retain the cubic at the parent."""
    a=POWER-LARGE
    b=RATE3-LARGE
    e=exp_lo(Q(1))
    need(0<a and b>0 and CUBIC*((2/(e*b))**2+a*(3/(e*b))**3)<a,'upper envelope')
    need(0<POWER-Q(1,3)<e*CONST/3,'one-edge envelope')
    L={Q(0):CONST,LARGE:Q(1)}
    A,B=tree(L,{Q(3,4):Q(1)},Z,ETA,Y)
    A[LARGE]-=1
    A[POWER]+=1
    A[RATE3]+=0
    terms=[]
    for p in sorted(set(A)|set(B)):
        need(p>=0 and (p or B[p]==0),'ordinary tail')
        terms.append((p,down(A[p]*S),down(B[p]*S),down(CUBIC*S) if p==RATE3 else 0,
                      sequence(p,False),sequence(p)))
    best=2*S*S
    at=-1
    for j in range(END+1):
        q=0
        for p,x,y,z,lo,hi in terms:
            m=x+y*j//DENS+z*j**3//DENS**3
            q+=m*(lo[j] if m>=0 else hi[j])
        if q<best:
            best,at=q,j
    # Linear interpolation, as in sides.certify, plus the cubic term.
    curvature=sum(p*p*abs(A[p])+3*p*abs(B[p]) for p in set(A)|set(B))+57*CUBIC/RATE3
    best-=up(S*S*curvature/(8*DENS**2))
    rest=A[0]
    for p in sorted(set(A)|set(B)):
        if p:
            need(p*UNTIL>=1,'decreasing')
            rest-=value(p,Q(UNTIL))*(abs(A[p])+UNTIL*abs(B[p]))
    print('ordinary margin millionths',best*10**6//S**2,'at',Q(at,DENS),
          'tail',down(rest*10**6))
    need(best>0 and rest>0,'unoccupied position')


def tails():
    need(2/(GAP-2*TAU)/4<=Q(59,100),'separation')
    need(Q(3,8)*Q(731,1000)/4<Q(7,100),'uv')
    need(3*Q(7,100)**2<Q(1,4)**3,'interpolation')
    need(Q(85,1000)**2*XI**3<Q(1,5)**3,'space')
    need(Q(37,100)/3-TAU>=RATE+Q(1,25),'time')
    need(50**2<400*exp_lo(Q(49,25)),'square')
    mass=sum(c*moment(p+RATE,n,Q(0),True) for (p,n),c in CHILD.items())
    need(mass<2 and Z*3/4<=1,'integrated child')
    need(COARSE==3*Q(1,5),'branching')
    far=200*COARSE**DEPTH/(1-COARSE)
    total=1+200*COARSE/(1-COARSE)
    sup=total/exp_lo(RATE*UNTIL,40)
    integral=total/exp_lo((RATE-TAU)*UNTIL,40)/(RATE-TAU)
    need(sup<CONST,'all lengths beyond mesh')
    print('weighted child mass thousandths',up(1000*mass),'deep paths amplitude millionths',up(10**6*far),
          'long u margin millionths',down(10**6*(CONST-sup)))
    return far,integral


def moment(b,n,w,hi):
    """Enclose integral from w to infinity of x^n exp(-b*x), b positive.

    Exponentiate using four equal steps so very small tails times w^10 are resolved.
    """
    need(b>0 and n>=0,'moment')
    y=Q(1,b)
    power=1
    for j in range(1,n+1):
        power*=w
        y=(power+j*y)/b
    return y*value(b/4,w,hi)**4


def positive_integral(p,n,w,hi):
    if p>0:
        return moment(p,n,Q(0),hi)-moment(p,n,w,not hi)
    need(hi and n==1,'growing term')
    return w*w*value(p,w)/2


@cache
def small(w):
    # Bound sqrt(1-exp(-2v)) by its tangent 1-exp(-2v)/2.
    s=0
    for (p,n),c in CHILD.items():
        q=p-TAU
        s+=c*(positive_integral(q,n+1,w,True)-positive_integral(q+2,n+1,w,False)/2)
    need(s>=0,'negative prefix')
    return s


def large(b,w):
    x=y=0
    for (p,n),c in CHILD.items():
        q=p+b
        y+=c*moment(q,n,w,True)
        x+=c*moment(q,n+1,w,True)
    return x+Q(59,100)*y,y


def prices(f):
    a,b=(COST[3],FLOOR[f]-COST[3]) if f<3 else (REST,REST)
    need(min(a,b)>=Q(37,100) and a<=COST[3] and b<=COST[f] and a+b<=FLOOR[f],'sector rates')
    tab=[]
    for j in range(SPLIT*LIMIT+1):
        w=Q(j,SPLIT)
        x,y=large(b-TAU,w)
        tab.append((up(S*small(w)),up(S*x),up(S*y),0,0))
    return sequence(a-TAU),sequence(a-TAU),tab


def main():
    print('all sides, cells',END,'width',Q(1,DENS),'depth below',DEPTH,'child monomials',len(CHILD),flush=True)
    ordinary()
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
    bare=sequence(POWER,False)
    correction=sequence(RATE3,False)
    base=down(S*CONST)
    fd=up(S*deep)
    area=0
    worst=2*S
    at=0
    for j,v in enumerate(vals):
        bound=unused[j]+3*v-(-fd*far[j]//S)
        target=base+bare[j+1]+down(CUBIC*correction[j+1]*j**3/DENS**3)
        margin=target-bound
        if margin<worst:
            worst=margin
            at=j
        area+=bound*inc[j+1]
    integrated=Q(area,DENS*S*S)+tail
    print('worst cell',Q(at,DENS),'bridge margin millionths',worst*10**6//S,
          'root integral thousandths',up(1000*integrated))
    need(worst>0 and integrated<9,'occupied position')
    reserve=Q(41,40)
    need((Z/reserve/XI)**128>=Q(4,3)/(Y**2*ETA**5),'cycles')
    marked(10**14,4*3*3**3*9*Z*(1+CONST)**3,1/reserve,5)


if __name__=='__main__':
    main()
