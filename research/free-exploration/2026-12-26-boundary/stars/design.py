"""Conditional star geometries in a spatial bipartition.

When r=1, '0' in a pattern means a weak limit of a rapidly alternating
external staple. The boundary values in the probes are in temporal gauge.
"""
from itertools import combinations

PAIRS = [(i,j) for i,j in combinations(range(6),2) if i//2!=j//2]
BASE = (0,2)
LABELS = ('equal','kernel','first','second')


def pattern(name):
    if isinstance(name,tuple):
        return dict(zip(PAIRS,name,strict=True))
    if name in ('free','ferro','anti'):
        return {p:{'free':0,'ferro':1,'anti':-1}[name] for p in PAIRS}
    if name=='defect':
        return {p:(-1 if p==BASE else 1) for p in PAIRS}
    # Split into the two triangles (0,3,4) and (1,2,5).
    upper = (0,3,4)
    cycle = [0,2,4,1,3,5]
    exterior = {tuple(sorted((a,b))):(-1)**j
                for j,(a,b) in enumerate(zip(cycle,cycle[1:]+cycle[:1]))}
    if name in ('split','frustrated','stripes'):
        return {p:1 if ((p[0] in upper)==(p[1] in upper)) else
                {'split':0,'frustrated':exterior.get(p),'stripes':-1}[name] for p in PAIRS}
    if name=='hinge':
        return {(a,b):int(((a in (0,3,4,5))==(b in (0,3,4,5)))) for a,b in PAIRS}
    raise ValueError(name)


def shape(mode,kind):
    w = pattern(kind)
    if mode=='frame':
        n = 6
        rows = [(s,[-a-1,b+1]) for (a,b),s in w.items() if s]
        observed = PAIRS[:]
    elif mode=='angle':
        n = 12
        rows = [(s,[-a-1-o,b+1+o]) for o in (0,6) for (a,b),s in w.items() if s and (a,b)!=BASE]
        rows += [(1,[-1,3,-9,7])]
        observed = [BASE,(6,8),(0,4),(2,4),(6,10),(8,10),*PAIRS[2:8]]
    else:
        raise ValueError(mode)
    if len(observed)!=12 or any(len(set(map(abs,x)))!=len(x) for _,x in rows):
        raise ValueError('geometry')
    # At zero coupling a nominal face is needed for the density diagnostic.
    if not rows:
        rows=[(1,[-1,3])]
    config = [[n,len(rows),0,0],*[[s,len(w),*w] for s,w in rows],
              *[[j//4,j%4,a+1,b+1,1] for j,(a,b) in enumerate(observed)]]
    return ''.join(' '.join(map(str,row))+'\n' for row in config)


if __name__=='__main__':
    print('relative words (zero-based)',PAIRS)
    for name in ['free','ferro','anti','defect','split','frustrated','stripes','hinge']:
        print(name,'fields',list(pattern(name).values()))
