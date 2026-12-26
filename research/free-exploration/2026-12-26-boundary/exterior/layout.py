"""Count the physical links of the charge bound without the analytical multiplicities."""
from collections import Counter
from itertools import product


def neighbor(x,L):
    for i in range(3):
        for s in (-1,1):
            y=list(x)
            y[i]=(y[i]+s)%L
            yield tuple(y)


def edge(a,b):
    return tuple(sorted([a,b]))


def direct(L,t):
    o=(0,0,0)
    offset=sum(t)
    sources={o,t}
    lv={o:'root',t:'root'}
    if offset==1:
        for x in sources:
            for y in neighbor(x,L):
                if y not in sources:
                    lv[y]='ax' if t[next(i for i in range(3) if x[i]!=y[i])] else 'side'
    else:
        out=Counter(y for x in sources for y in neighbor(x,L))
        for x,n in out.items():
            if n==1:
                lv[x]='tip'
    result=Counter()
    used={edge(x,y) for x in lv for y in neighbor(x,L)}
    for a,b in used:
        result['/'.join(sorted([lv.get(a,'blank'),lv.get(b,'blank')]))]+=1
    if offset==1:
        i=next(i for i in range(3) if t[i])
        for v in neighbor(o,L):
            if v[i]:
                continue
            z=tuple(a+b for a,b in zip(v,t))
            path=(o,t,z,v,o)
            seen=Counter()
            for a,b in zip(path,path[1:]):
                seen['/'.join(sorted([lv[a],lv[b]]))]+=1
            if seen!=Counter({'root/root':1,'root/side':2,'side/side':1}):
                raise ArithmeticError(('missing face',seen))
    return result


def test(L):
    rows=Counter()
    for v in product(range(L//2+1),repeat=3):
        d=sum(v)
        if d==0:
            continue
        layout=direct(L,v)
        if d==1:
            wanted=Counter({'root/root':1,'ax/root':2,'root/side':8,'ax/blank':10,
                            'blank/side':32,'side/side':4})
            kind='adjacent'
        else:
            shared=2 if d==2 and max(v)==1 else int(d==2)
            side=layout['tip/tip']
            if not 0<=side<=6*int(d==3):
                raise ArithmeticError((L,v,layout))
            wanted=Counter({'blank/root':2*shared,'root/tip':12-2*shared,
                            'blank/tip':60-10*shared-2*side,'tip/tip':side})
            kind=f'{min(d,4)}:{shared}:{side}'
        if +layout!=+wanted:
            raise ArithmeticError((L,v,layout,wanted))
        rows[kind]+=1
    print(L,sum(rows.values()),sorted(rows.items()))


if __name__=='__main__':
    for length in (6,7,8,9,10,13,16):
        test(length)
