"""Check finite cross sections and re-sum the budget as geometric slices."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement


def require(test,detail):
    if not test:
        raise ArithmeticError(detail)


def test(L):
    # Use endpoint sets of transverse edges, no line-graph degree formula.
    edges=[frozenset(((i,j),((i+1-a)%L,(j+a)%L)))
           for i in range(L) for j in range(L) for a in (0,1)]
    start=edges[0]
    positions=set()
    for i in range(L):
        for j in range(L):
            vertices={(x%L,y%L) for x in (i,i+1) for y in (j,j+1)}
            if start<=vertices:
                positions.update(e for e in edges if e<=vertices)
    one={e for e in edges if not start.isdisjoint(e)}
    count=weight=0
    targets=set()
    for e in edges:
        left={start,e}
        for f,g in combinations_with_replacement(edges,2):
            right={f,g}
            if not left&right:
                continue
            nodes={(0,t) for t in left}|{(1,t) for t in right}
            reached={(0,start)}
            while True:
                nxt=reached|{(i,t) for i,t in nodes for j,s in reached
                             if (i==j and t&s) or (i!=j and t==s)}
                if reached==nxt:
                    break
                reached=nxt
            if reached==nodes:
                targets.update(right)
                count+=1
                weight+=len(right)
    require(len(positions)<=7 and len(one)<=7 and len(targets)<=25,L)
    print('period',L,'k=2',len(positions),'k=4',len(one),'k=8',len(targets),
          'connected placements',count,'with exit multiplicity',weight)


def cuts():
    n=0
    for L in range(6,110):
        for p in (0,1):
            for q in range(p+1,2*L):
                d=q//2-p
                other=L-(q+1)//2
                m=min(d,other)
                if m<1:
                    continue
                # least number of occupied positions to connect to the midpoint
                # from either endpoint, given the first route is occupied.
                for u,v in ((d,other),(other,d)):
                    mid=(v-1)//2
                    cost=2*u+2*min(mid+1,v-mid)
                    require(2*cost>5*m,(L,p,q))
                    n+=1
    print(n,'unused midpoint cuts')


def estimate():
    # Use larger simple rational constants. The estimates are independent
    # of the closed generating function for the two-dimensional series.
    a=Q(7,40)
    b=Q(133,200)
    x=90
    y=Q(1,7200)
    g=Q(1,200)
    def t(tau):
        s=3-2*tau
        return (Q(9,16)/(s-Q(3,2))+Q(3,16)/(s+Q(1,2)))/(2*s**3)
    def d(rate):
        s=Q(3,2)-2*g
        return 4/((rate-g)*s)+6/s**2
    require(t(g)<Q(80664,10**7) and d(Q(19,100))<Q(1722,100),'constants')
    solo=d(Q(1,4))/b**4+6*(t(g)**3+Q(10,84)*t(g+Q(1,20))**2)
    total=end=Q(0)
    for j in range(12):
        for k in range(4*j,4*j+12):
            # ratios of consecutive terms are <1/50 along either tail.
            factor=Q(x)**j*y**(k-2*j)*a**(-k)
            correction=Q(50,49)**((j==11)+(k==4*j+11))
            end+=factor*correction*3*(2*k+5)**2*50
            if k==0:
                total+=t(g)
            elif k in (1,3,5):
                continue
            elif (j,k)==(1,4):
                total+=factor*a**4*solo
            else:
                l={(0,2):7,(2,8):25}.get((j,k),2*(2*k+3)**2)
                total+=factor*d(Q(19,100))*l*correction
    require(total*x<Q(896,1000) and end<3804,'resummation')
    require(Q(2*x)*end**2/(1-x*total)<3*10**10,'two routes')
    print('bounded geometric sum x 10^12 <',int(x*total*10**12)+1,'end <',int(end)+1)


if __name__=='__main__':
    for length in (6,7,9):
        test(length)
    cuts()
    estimate()
