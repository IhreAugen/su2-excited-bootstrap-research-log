"""Enumerate extensions without using the order of insertion in octa.fill."""
from fractions import Fraction as F
from functools import cache
import octa


@cache
def degrees(m):
    return tuple(sum((m>>i)&1 for i,e in enumerate(octa.edges) if a in e) for a in range(6))


@cache
def components(m):
    # Sets of rays joined by the new faces, treating distinct new paths separately.
    parts=[]
    for e,edge in enumerate(octa.edges):
        if m>>e&1:
            use=set(edge)
            for y in parts.copy():
                if y&use:
                    use|=y
                    parts.remove(y)
            parts.append(use)
    return tuple(sum(1<<x for x in y) for y in parts)


@cache
def candidates(old):
    d=degrees(old)
    options=[]
    a=4095^old
    while a:
        f=degrees(a)
        if max(x+y for x,y in zip(d,f))<=2:
            end=sum(1<<i for i,w in enumerate(f) if w==1)
            # A new component starts at an active old ray. Hence it is a
            # path. Each endpoint either finishes one of these incidences or
            # consumes one missing side. A path joining two active
            # endpoints may also split once at an internal ray.
            options.append((a,end))
        a=(a-1)&(4095^old)
    return tuple(options)


def verify():
    z=F(2,5)
    p=F(1,1024)
    count=0
    tested=0
    for old,active in octa.states():
        value=F()
        for a,end in candidates(old):
            if active&end!=active or not all(group&active for group in components(a)):
                continue
            b=(end^active).bit_count()
            term=(z*(1+p)**2)**a.bit_count()*p**b
            multiplicity=1
            for group in components(a):
                if (group&active).bit_count()==2:
                    choices=group.bit_count()-2
                    term*=1+choices*p**2
                    multiplicity*=1+choices
            count+=multiplicity
            value+=term
        octa.require(value==octa.fill(old,active,p),(old,active,value,octa.fill(old,active,p)))
        tested+=1
    print('checked',tested,'states and',count,'valid geometrical extensions')


if __name__=='__main__':
    verify()
