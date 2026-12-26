"""Time weights, long strings and the explicit sparse-complexity budget."""
from fractions import Fraction as Q
from math import factorial
from bounds import certificate,require

B=Q(53,500)
X=Q(13,50)
A=Q(1,10)
ETA=Q(33,250)
S=3-A-3*B
D=S+B
MAX_CORNER_FACES=12


def check_chain():
    print('s, d, slack, s-slack', S,D,ETA,S-ETA)
    certificate(B,A+ETA,X)
    e_lower=sum(Q(1,factorial(i)) for i in range(5))
    q=3*B/(e_lower*ETA)
    print('Schur upper, rounded:',q,Q(9,10))
    require(q<Q(9,10),'chain ratio')
    q=Q(9,10)
    endpoint=X/(D-Q(3,2))
    branch=X/(S-Q(3,4))
    value=endpoint*q**MAX_CORNER_FACES/(1-q)
    print('pendant root',branch,'two ends',endpoint,'all lengths >=13',value)
    require(max(branch,endpoint,value)<1,'end integrals')


def count():
    # Integer coefficients relative to H.
    critical=3
    paths=2*critical
    special=critical+MAX_CORNER_FACES*paths
    raw=critical+4*special
    nodes=raw+special+4*raw
    special_weight=1+4*special
    slot_weight=4*special_weight+16*raw
    entropy=3*slot_weight
    record=128*nodes+special_weight+special+1
    # Slot partitions, heat bounds, indices and time-tree integrals.
    raw_bits=2*entropy+4*slot_weight+2*entropy
    total=record+raw_bits+special
    print('critical,paths,special,raw,nodes',critical,paths,special,raw,nodes)
    print('special weights,slot weights,entropy',special_weight,slot_weight,entropy)
    print('record,raw bits,special activity,total',record,raw_bits,special,total)
    require(total<10**6,'budget')
    require(2*100**100<101**100,'reserve for sparse indices')
    a=Q(101,104)/Q(99,100)
    tail=16*a*(1+a)/(1-a)**3
    print('rooted lag tail polynomial',a,tail)
    require(tail<2**39,'final marks')


if __name__=='__main__':
    check_chain()
    count()
