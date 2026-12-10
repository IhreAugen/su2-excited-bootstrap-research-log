"""Spin label / rank counting, no data imported from the analytic endpoint script."""
from itertools import combinations,product
from collections import Counter
from fractions import Fraction as F
from math import prod
def check(x,msg):
    if not x:raise ArithmeticError(msg)
def edge(x,i):return (x,i)
def step(x,i):return tuple(v+(k==i) for k,v in enumerate(x))
def face(p):
    x,i,j=p
    return {edge(x,i),edge(x,j),edge(step(x,i),j),edge(step(x,j),i)}
def coefficient_rank(labels,checkerboard):
    vertices={}
    for (x,i),dim in labels.items():
        y=step(x,i)
        if checkerboard and sum(x)%2:x,y=y,x
        vertices.setdefault(x,[[],[]])[0].append(dim)
        vertices.setdefault(y,[[],[]])[1].append(dim)
    def local(out,inn):
        if not out or not inn:return 1
        if len(out)==1:return out[0]
        if len(inn)==1:return inn[0]
        raise ArithmeticError("rank enumeration assumes degree at most three")
    return prod(local(*v) for v in vertices.values())
def run(checkerboard):
    base=((0,0,0),0,1);root=((0,0,0),0)
    ps={(x,i,j):None for x in product(range(-2,3),repeat=3) for i,j in combinations(range(3),2)}
    ed={p:face(p) for p in ps}
    column=Counter(); rooted=Counter()
    for p,q in combinations(ps,2):
        ep,eq=ed[p],ed[q]; inter=ep&eq
        if len(inter)!=1 or (root not in (ep|eq) and base not in (p,q)):continue
        labels={e:2 for e in ep^eq};rank_trace=coefficient_rank(labels,checkerboard)
        labels[next(iter(inter))]=3;rank_mixed=coefficient_rank(labels,checkerboard)
        if root in ep|eq:rooted[rank_trace,rank_mixed]+=1
        if base in (p,q):column[rank_trace,rank_mixed]+=1
    if checkerboard:
        check(rooted=={(1,1):42} and column=={(1,1):12},'checkerboard ranks')
        check(F(2,3)*135/16**2==F(45,128),'f2 scaled')
        check(F(81,12*16)==F(27,64),'D1 scaled')
    else:
        check(rooted=={(16,16):28,(4,12):14} and column=={(16,16):8,(4,12):4},'positive-axis ranks')
        # sqrt(12)<7/2. ||hf2|| <= [27+28*12+14*(3/2)*(2+7/2)]alpha^2.
        rootbound=27+28*12+14*F(3,2)*(2+F(7,2))
        # For B1*chi, multiply the adjacent bound by 2 because there is no factor 1/2.
        columnbound=27+8*24+4*3*(2+F(7,2))
        check(rootbound<=480 and F(2,3)*rootbound/32**2<=F(5,16),'f2 budget')
        check(columnbound/(3*8*32)<=F(3,8),'D1 budget')
    print('checkerboard' if checkerboard else 'positive axes',dict(rooted),dict(column))
if __name__=='__main__':
    run(False);run(True)
