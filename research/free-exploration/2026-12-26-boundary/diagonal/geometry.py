"""Build the diagonal torus from its two parity sublattices and test all mirror cuts."""
from collections import Counter
from itertools import product


def require(test, why):
    if not test:
        raise ValueError(why)


def inspect(m):
    n=2*m
    # A normal z-period >= 3 suffices for this incidence test.
    lz=6
    sites=set((u,v,z) for u,v,z in product(range(n),range(n),range(lz)) if (u-v)%2==0)
    shifts=[(1,1,0),(1,-1,0),(0,0,1)]

    def move(p, axis):
        return tuple((x+y)%z for x,y,z in zip(p,shifts[axis],(n,n,lz)))

    def square(p,i,j):
        return (p,move(p,i),move(move(p,i),j),move(p,j))

    faces = {}
    marks = {}
    for p in sites:
        for i,j in [(0,1),(0,2),(1,2)]:
            f=square(p,i,j)
            require(len(set(f))==4 and set(f)<=sites,'invalid square')
            faces[frozenset(f)]=f
            if j==2:
                cell=(p[0],(p[1]-(i==1))%n,p[2])
                require(cell not in marks and i==(cell[0]+cell[1])%2,'cell parity')
                marks[cell]=frozenset(f)
    require(len(marks)==n*n*lz and len(faces)==3*len(sites),'torus volume')
    counts=Counter()
    for axis,axis0 in product((0,1),range(n)):
        def mirror(p):
            q=list(p)
            q[axis]=(2*axis0-p[axis])%n
            return tuple(q)
        def part(p):
            k=(p[axis]-axis0)%n
            return 0 if k in (0,m) else 1 if k<m else -1
        for key,f in faces.items():
            reflected=frozenset(map(mirror,f))
            require(reflected in faces,'not a symmetry')
            roles=[part(t) for t in f]
            if 1 in roles and -1 in roles:
                counts['cut']+=1
                require(f[0][2]==f[2][2] and roles.count(0)==2,'not crossing xy')
                require(reflected==key,'cut reflection')
                require(all(mirror(t)==t for t in f if not part(t)),'seam moves')
                a,b=[t for t in f if part(t)]
                require(mirror(a)==b,'wrong two-edge path')
            else:
                counts['one half']+=1
        for cell,f in marks.items():
            k=list(cell)
            k[axis]=(2*axis0-1-k[axis])%n
            require(frozenset(map(mirror,f))==marks[tuple(k)],'slab label')
    print('M',m,'volume',len(sites),'marked',len(marks),'cuts',2*n,
          'crossing checks',counts['cut'],'one-side checks',counts['one half'])


def usual_torus():
    # Comparing the lift to the cube shows why the second fixed plane
    # cannot just be declared a reflecting seam in the original torus.
    for n in (6,7,8,9):
        base=[((x+y)%(2*n),(x-y)%(2*n)) for x,y in product(range(n),repeat=2)]
        copy=[((u+n)%(2*n),(v+n)%(2*n)) for u,v in base]
        require(len(set(base+copy))==2*n*n,'cover')
        cut={(i,(-i)%n) for i in range(n)}
        seed=(1,0)
        reached,stack={seed},[seed]
        while stack:
            x,y=stack.pop()
            for a,b in [(1,0),(-1,0),(0,1),(0,-1)]:
                q=((x+a)%n,(y+b)%n)
                if q not in reached|cut:
                    reached.add(q)
                    stack.append(q)
        require(len(reached)==n*n-n,'bad negative control')
        print('ordinary',n,'fixed diagonal removed: one component of',len(reached))


if __name__=='__main__':
    for M in (3,4,5,6):
        inspect(M)
    usual_torus()
