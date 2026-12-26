"""Uniform charge floor for distinct access rungs, including adjacent ones."""
from fractions import Fraction as Q
from itertools import product
from charge import need,BARE,COST

FLOOR={1:Q(11,10),2:Q(1),3:Q(23,25)}
REST=Q(23,50)


def private():
    # On the simultaneous scalar vacuum branch the character tail l>=2
    # has electric energy >=4 and |W|<=1. The two remaining Schur pivots
    # at energy -4/25 are enough for a lower bound on the entire pair.
    loss=Q(4,25)
    two=4+loss-1
    one=Q(3,2)+loss-1/(4*two)
    zero=loss-1/(4*one)
    need(min(two,one,zero)>0,'private pressure')
    shift=Q(2,25)
    need(Q(3,37)>shift,'one removed face')
    print('private pressure',loss,'last pivot',zero,'trial shift',shift)
    return loss,shift


def common(f,loss,shift):
    """Bound a pair of degrees at most 3 and f after removing the common face."""
    # Cost in the constant common-rail block. If f=1 the second rung is
    # isolated after removal, so the first rung gets the one-root improvement.
    base={0:Q(3,4),**BARE}
    p0=(COST[2]+base[0]) if f==1 else (base[2]+base[f-1])
    lam=Q(1,2) if f==1 else Q(2,3)
    mu=FLOOR[f]-shift
    q=Q(6,5)-mu-lam*(f+1)*(loss-shift)
    need(q>0,'common complement')
    # Root labels 0 and >=2 have outgoing kinetic energy at least 3/4.
    # For label 1, probabilities 1/4 and 3/4 give energies 0 and 2.
    laws=(((Q(3,4),Q(1)),),((Q(0),Q(1,4)),(Q(2),Q(3,4))))
    def cost(a,b):
        return sum(x*y/(q+lam*(u+v)) for u,x in a for v,y in b)/4
    ret=max(cost(a,b) for a,b in product(laws,repeat=2))
    need(p0-mu-ret>0,'return')
    print('second degree',f,'joint floor',FLOOR[f],'empty',p0,'high',q,
          'return',ret,'margin millionths',int((p0-mu-ret)*10**6))


def main():
    loss,shift=private()
    for f in (1,2,3):
        need(FLOOR[f]>=2*REST,'split')
        common(f,loss,shift)
        for d in (1,2,3):
            need(BARE[d]+BARE[f]>=FLOOR[f],'nonadjacent')
            need(COST[d]>=REST and COST[d]>=COST[3],'single')
            need(COST[3]+COST[f]>=FLOOR[f],'overlap')
    print('all nine ordered pairs; common per-rung floor',REST)


if __name__=='__main__':
    main()
