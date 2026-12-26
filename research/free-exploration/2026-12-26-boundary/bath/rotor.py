"""One frequency. O(4)-covariant oscillator polynomials in t=x.z and s=z.z-t^2."""
from fractions import Fraction as Q
from math import factorial


def basis(nmax, vector):
    for n in range(nmax+1):
        for b in range(1+int(vector)):  # b=1 denotes the transverse covariant z-t x
            for j in range((n-b)//2+1):
                yield b,n-b-2*j,j


def metric(index):
    b,k,j=index
    return factorial(k)*factorial(2*j+1)*(2*j+3 if b else 1)


class Pol(dict):
    """Scalar f(t,s)."""
    def add(self, monomial, value):
        self[monomial]=self.get(monomial,0)+value

    def times(self, c=1, t=0, s=0):
        return Pol({(i+t,j+s):v*c for (i,j),v in self.items()})

    def __add__(self, other):
        p=Pol(self)
        for k,v in other.items():
            p.add(k,v)
        return p

    def dt(self):
        return Pol({(i-1,j):v*i for (i,j),v in self.items() if i})

    def angular(self):
        # Partial in t at fixed z.z.
        ds=Pol({(i+1,j-1):-2*v*j for (i,j),v in self.items() if j})
        return self.dt()+ds

    def h(self):
        p=self.angular()
        return p.times(Q(3,4),t=1)+p.angular().times(Q(-1,4),s=1)


def column(index, vector, omega):
    b,k,j=index
    f=Pol({(k,j):Q(1)})
    y=f.h()+f.times(omega*(k+2*j+b))+f.times(-1,t=1)+f.dt().times(-1)
    components=[y,Pol()]
    if vector:
        der=f.angular()
        if b:
            components=[f.times(Q(-3,2),t=1)+der.times(Q(1,2),s=1),
                        y+f.times(Q(1,2))+der.times(Q(1,2),t=1)]
        else:
            components=[y+f.times(Q(3,4)),der.times(Q(-1,2))]
    return {(c,i,l):v for c,p in enumerate(components) for (i,l),v in p.items() if v}


def action(indices, vector, omega):
    entries=[column(key, vector, omega) for key in indices]
    row={key:i for i,key in enumerate(indices)}
    for i,entry in enumerate(entries):
        for key,c in entry.items():
            if key in row:
                d=entries[row[key]].get(indices[i],0)
                if c*metric(key)!=d*metric(indices[i]):
                    raise ValueError((i,key,c,d))
    return entries
