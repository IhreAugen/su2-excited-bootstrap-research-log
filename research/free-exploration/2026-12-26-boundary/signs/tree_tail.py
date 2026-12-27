"""Disjoint private suffixes and short-window Fourier budgets, exact arithmetic."""
from collections import deque
from fractions import Fraction as F
from random import Random


def require(ok):
    if not ok:
        raise ArithmeticError('tree estimate')


def check(L,R,seed):
    rng=Random(seed)
    vertices=[(i,j) for i in range(L) for j in range(L)]
    def add(x,y):
        return tuple((a+b)%L for a,b in zip(x,y))
    def distance(x,y):
        return sum(min(abs(a-b),L-abs(a-b)) for a,b in zip(x,y))
    def around(x):
        dirs=[(1,0),(-1,0),(0,1),(0,-1)]
        rng.shuffle(dirs)
        return [add(x,d) for d in dirs]
    root=vertices[0]
    q=deque([root])
    paths={root:()}
    while q:
        x=q.popleft() if not seed else q.pop()
        for y in around(x):
            if y not in paths:
                paths[y]=paths[x]+((x,y),)
                q.append(y)
    require(len(paths)==L*L)
    order=sorted(vertices,key=lambda i:len(paths[i]))
    groups=[]
    shallow=0
    for x in order:
        if len(paths[x])<R:
            shallow+=1
            continue
        for cluster in groups:
            if all(distance(x,y)>2*R for y in cluster):
                cluster.append(x)
                break
        else:
            groups.append([x])
    require(shallow<=(2*R+1)**2 and len(groups)<=(4*R+1)**2)
    for group in groups:
        visible=set()
        for x in group:
            suffix=set(paths[x][-R:])
            require(len(suffix)==R and not suffix & visible)
            visible.update(paths[x])
    print('period',L,'depth cutoff',R,'tree',seed,'shallow',shallow,
          'colors',len(groups),'largest',max(map(len,groups)))


def main():
    for a in (F(1), F(1,4), F(1,40), F(1,80)):
        m0=4
        while 392*F(7,10)**((m0-4)//2)>a/8:
            m0+=2
        print('threshold',a,'m0',m0,'R at h=1/2',14*m0)
    for L,R in [(13,2),(16,3),(25,4),(32,5)]:
        for seed in (0,1,73):
            check(L,R,seed)


if __name__=='__main__':
    main()
