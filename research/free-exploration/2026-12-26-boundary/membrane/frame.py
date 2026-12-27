"""Check the projected cost, the block geometry, and endpoint inequalities."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import factorial


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def shift(x, a, L):
    return tuple((t+(i==a))%L for i,t in enumerate(x))


def lattice(L):
    M = L//5
    blocks = [set((j+d)%L for d in (-1,0,1,2)) for j in range(0,5*M,5)]
    def owner(e):
        x,i = e
        y=shift(x,i,L)
        return {a for a,S in enumerate(blocks) if x[0] in S or y[0] in S}

    B = {(0,0,0):'c',(1,0,0):'c', (L-1,0,0):'h',(2,0,0):'h'}
    for s in (0,1):
        for a in (1,L-1):
            B[(s,a,0)] = B[(s,0,a)] = 'k'
    cells = Counter()
    for x in product(range(L),repeat=3):
        for i in range(3):
            y = shift(x,i,L)
            if x in B or y in B:
                sign = '+' if x[0]==0 and i==0 else '-'
                cells[sign+''.join(sorted([B.get(x,'0'),B.get(y,'0')]))]+=1
                check(owner((x,i))=={0},'active edge')
            for k in range(i):
                faces=((x,i),(x,k),(y,k),(shift(x,k,L),i))
                check(len(set.union(*(owner(e) for e in faces)))<=1,'independent blocks')
    total=Counter((j+t)%L for j in range(0,5*M,5) for t in range(L))
    check(min(total.values())==max(total.values())==M,'average orientation')
    return cells


def cost(count):
    # Every row represents (constant + row . [c,h,k])^2.
    gram=[[0]*4 for _ in range(4)]
    for code,number in count.items():
        word=code[1:]
        row=[int(word=='cc'),0,0,0]
        for i,x in enumerate(word):
            if x=='0':
                continue
            sign=1 if i==0 or code[0]=='+' else -1
            row[1+'chk'.index(x)]+= -sign
        for j,u in enumerate(row):
            for l,v in enumerate(row):
                gram[j][l]+=u*v*number
    # Solve the three normal equations.
    A=[[Q(x) for x in row[1:]+[-row[0]]] for row in gram[1:]]
    for j in range(3):
        check(A[j][j]>0,'convexity')
        A[j]=[x/A[j][j] for x in A[j]]
        for i in range(3):
            if i!=j:
                A[i]=[x-y*A[i][j] for x,y in zip(A[i],A[j])]
    z=[Q(1)]+[row[-1] for row in A]
    eta=sum(gram[i][j]*u*v for i,u in enumerate(z) for j,v in enumerate(z))
    print('vertex controls',*z[1:],'kinetic coefficient',eta)
    return eta


def constants(eta):
    n,L=36,6
    qmax=Q(1,10**5*n)
    w=2*(Q('0.31276')-Q('0.08185266'))
    B=Q('0.92363')
    v=Q(233,200)
    A=Q('3.17145')
    check(2*(w+qmax*(1+Q(2,3*L**3)))<B,'magnetic budget')
    actual=2*(eta*v+B/v)
    check(actual<A and eta*v>B/v,'action')
    prob=Q(999,1000)
    check(1-6*qmax>prob,'event')
    # Use pi < 22/7, log(37) < 4.
    loss=(A*n*6*qmax+Q(22,7)*(eta*v-B/v+B*4/(v*n)))/prob
    check(loss<Q(29,100) and prob*(1-loss)/2>Q(1,3),'excess')
    check(A>=3 and 3*(3*n)**5>10**5*n*L*factorial(5),'other case')
    print('pressure secant',w,'leading action',actual,'spare',A-actual)
    print('logarithmic loss <=',loss,'probability prefactor >=',prob*(1-loss)/2)


if __name__=='__main__':
    counts=lattice(6)
    print('single source edge inventory',*sorted(counts.items()))
    for L in (7,8,9,10,11,14,15,16,19,20,21):
        check(counts==lattice(L),'short bonds')
    print('periods checked',6,7,8,9,10,11,14,15,16,19,20,21)
    constants(cost(counts))
