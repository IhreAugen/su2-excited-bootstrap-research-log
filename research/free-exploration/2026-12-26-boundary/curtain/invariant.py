"""Physical angular invariance and the remaining charge sectors, |r_e| <= 1."""
from fractions import Fraction as Q
from charge import need,private


def interval(d,goal,pair,lo,hi):
    # S=sum of the incident r_e^2 in [lo,hi].  The interaction weight
    # left in a parent with n excited local pairs is <= min(d-n,hi).
    p=(Q(1),)*3
    low=Q(20)
    for n in range(d,-1,-1):
        z,o,h=p
        c=n*pair+lo*Q(3,37)-goal
        weight=Q(n+1,4)*min(hi,d-n)
        p=(c-weight/o,c+Q(3,4)-weight*(1/z+3/h)/4,c+2-weight/min(o,h))
        low=min(low,*p[int(not n):])
        need(low>0,(d,goal,lo,hi,n,p))
    return low


def run():
    a=Q(59,500)
    g=Q(6,5)
    for d,t in ((4,Q(17,20)),(5,Q(7,10)),(6,Q(12,25)),(7,Q(0))):
        conditional=1-d*a/g
        margin=1+conditional-2*d*a*g/(g*g-t*t)
        need(conditional>0 and 3*Q(9,25)>t,'conditional or odd')
        need((margin>0)==(d<7),'threshold')
        print('degree',d,'time',t,'conditional',conditional,'margin',margin,
              'first comparison',Q(3,4*(d+1)) if margin>0 else 'test fails')
    for d,goal,pair in ((4,Q(9,25),g),(5,Q(1,3),Q(13,10)),(6,Q(23,100),Q(32,25))):
        private(pair,Q(3,4*d))
        other=[Q(9,25),Q(2,d+1),Q(3,d+3),Q(9,4*(d+1))]
        need(min(other)>=goal,'odd pair, integer spin, two rungs or >=3')
        # Monotonic in the number of incident edges at fixed S, by
        # adding inactive dummy pairs with zero coupling if necessary.
        m=min(interval(d,goal,pair,Q(k,64),Q(k+1,64)) for k in range(d*64))
        print('degree',d,'full',goal,'cells',d*64,'minimum millionths',int(m*10**6))


if __name__=='__main__':
    run()
