"""Positive weights for repeated faces and any number of closed single shells."""
from mixed import estimate
from fractions import Fraction as Q
from surgery import density,evaluate,surface_graph,require
from shapes import count
from bounds import columns
from surface import degrees,fill,EDGES

ZSTAR=Q(439,1000)


def vertex():
    masks=[]
    for i in range(1<<len(EDGES)):
        d=degrees(i)
        if 1 in d and max(d)==2:
            masks.append(sum(ZSTAR**(i^x).bit_count() for x in fill(i)))
    print('front vertex states',len(masks),'max',max(masks))
    require(max(masks)<1,'vertex estimate')


def report(label,y):
    scale=10**9
    print(label,'ceiling in billionths',-(-y.numerator*scale//y.denominator))


def moment(g,C,t,items):
    z=t/(4*g)
    d=(Q(3,2)-g-C)/2
    require(0<d<g and z<ZSTAR,'tilt and extension slack')
    # Direct integration for the smallest shell; two disjoint tilted paths for the rest.
    f=density(surface_graph([(0,0,0)]),g)
    cube=evaluate({(p-Q(3,2)+C,k):m*t**6 for (p,k),m in f.items()})
    K=t**2/(2*g)/(1-(d/g)**2)**5
    print('gamma',g,'tilt',d,'growth',z,'vertex',ZSTAR)
    report('corner cube',cube)
    tail=K*(z/ZSTAR)**30
    report('all areas >=32',tail)
    require(items[6]==(1,1,0),'anchored unit cube')
    totals=[]
    for i,label in [(1,'corner'),(2,'flat')]:
        small=K*sum(row[i]*z**(n-2) for n,row in items.items() if n>6)
        value=items[6][i]*cube+small+tail
        report(label+' up to 30 excluding cube',small)
        report(label+' complete',value)
        totals.append(value)
    return max(totals)


def run(items):
    a,t=Q(1,30),Q(101,100)
    H,B,C=Q(9,250),Q(3,25),Q(7,125)
    g=Q(3,4)-a/4-C
    s=3-a-3*B
    x=t**2/4
    vertex()
    value=moment(g,C,t,items)
    require(value<H,'shell Laplace bound')
    print('a',a,'event factor',t,'H',H,'B',B,'C',C,'s',s,'x',x)
    mix=estimate(s,Q(3,2))
    require(set(mix)=={1,2},mix)
    rows=columns(s,x)
    require(s>Q(3,2)>B and s>B and C<Q(3,2),'time integrability')
    for i in [1,2,3]:
        p=sum(row[i] for row in rows.values())
        q=(2*rows[1][i]+rows[2][i])*Q(1,3)
        r=Q(int(i==1),4)
        p1=p+3*H*(r+x*mix[i])
        q1=q+H*r
        print('degree',i,'mixed',mix[i],'pair-only additions',p,q)
        report('pair ratio',p1/B**i)
        report('shell ratio',q1/C**i)
        require(p1<B**i and q1<C**i,'both inductions')
        if i==1:
            report('pair capacity',(B-p)/(3*(r+x*mix[i])))
            report('shell capacity',4*(C-q))
    print('pair root',x/(s-B),'shell root',3*H)
    root=2*x/(s-B)+3*H
    # With a fixed first marked face, choose any of the remaining events.
    y=Q(201,200)/t
    k=2
    while k*y>k-1:
        k+=1
    print('first mark',root,'second mark maximum at',k,'or next at equality')
    report('two marks',root*(k-1)*y**k)
    require(root*(k-1)*y**k<24,'marked bound')


if __name__=='__main__':
    run(count(30))
