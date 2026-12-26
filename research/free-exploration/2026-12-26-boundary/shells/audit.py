"""Independent rooted growth and four-spin test around a lattice edge."""
from collections import Counter
from itertools import combinations
from math import isqrt

D=32
AXES=(1,D,D*D)
MOVES=AXES+tuple(-x for x in AXES)
ZERO=15*sum(AXES)


def check_piece(A):
    # Dual edges joining an inside to an outside cube are precisely the faces.
    faces={tuple(sorted((p,p+d))) for p in A for d in MOVES if p+d not in A}
    pending=set(faces)
    todo=[pending.pop()]
    b=f=0
    while todo:
        x,y=todo.pop()
        for d in MOVES:
            if abs(d)==y-x:
                continue
            s=x+d
            t=y+d
            if (s in A)==(t in A):
                if (s in A)==(x in A):
                    neighbor=tuple(sorted((y,t)))
                else:
                    neighbor=tuple(sorted((x,s)))
                b+=1
            elif (s in A)!=(x in A):
                return   # four crossings at the same edge
            else:
                neighbor=(s,t)
                f+=1
            if neighbor not in faces:
                raise ArithmeticError('missing dual neighbor')
            if neighbor in pending:
                pending.remove(neighbor)
                todo.append(neighbor)
    if not pending:
        if b+f!=len(faces)*4:
            raise ArithmeticError('dual degree')
        return b//2,f//2


def audit(limit=30):
    # Never translate or sort a partly grown shape. Descendants cannot
    # re-add any older excluded boundary element.
    maximum=isqrt(limit**3//216)
    if maximum>=15:
        raise ValueError('increase radix')
    bends,flats,counts=Counter(),Counter(),Counter()
    visited=Counter()
    def grow(A,candidates,forbidden,lines,n):
        while candidates:
            p=candidates.pop()
            forbidden.add(p)
            i,j=divmod(ZERO+p,D)
            k,l=divmod(i,D)
            m=lines|{(0,k,l),(1,k,j),(2,l,j)}
            if 2*len(m)>limit:
                continue
            B=A|{p}
            a=n+6-2*sum((p+d) in A for d in MOVES)
            visited[len(B)]+=1
            if a<=limit:
                result=check_piece(B)
                if result:
                    b,f=result
                    counts[a]+=1
                    bends[a]+=b
                    flats[a]+=f
            if len(B)<maximum:
                fresh={p+d for d in MOVES if p+d>0 and p+d not in forbidden}
                grow(B,candidates|fresh,forbidden.copy(),m,a)
    grow(set(),{0},set(),set(),0)
    print('volumes',sorted(visited.items()))
    return {n:(v,bends[n]//12,flats[n]//6) for n,v in counts.items()}


if __name__=='__main__':
    result=audit()
    from shapes import count
    comp=count(30)
    if result!=comp:
        raise ArithmeticError((result,comp))
    print('matched areas and both incidence counts',len(result),'boundaries',sum(x[0] for x in result.values()))
