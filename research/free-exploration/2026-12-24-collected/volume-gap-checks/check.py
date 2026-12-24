"""Exact finite checks for the SU(2) research note. Python 3.10+, standard library only."""
from fractions import Fraction as F
from itertools import combinations, product

def check(condition, tag):
    if not condition:
        raise ArithmeticError(tag)

def c(n):
    return F(n*(n+2), 4)  # n = twice spin
def w(n):
    return c(n) * (F(2,3) if n >= 2 else 1)
def channels(n,m):
    for l in range(abs(n-m),n+m+1,2):
        yield l, F(l+1,(n+1)*(m+1)), (c(n)+c(m)-c(l))/2

def cg_tests():
    for n,m in product(range(1,33),repeat=2):
        ch = list(channels(n,m))
        ma = sum(p*abs(g) for l,p,g in ch)
        high = sum(p*abs(g) for l,p,g in ch if l>=2)
        check(sum(p for l,p,g in ch)==1,"dimension")
        check(sum(p*g for l,p,g in ch)==0,"first moment")
        check(sum(p*g*g for l,p,g in ch)==c(n)*c(m)/3,"second moment")
        bound = F(2,3)*w(n)*w(m)
        check(ma<=bound,"mean absolute")
        if min(n,m)==1:
            check(ma==c(max(n,m))/(max(n,m)+1) and high*2>=ma,"spin half")
        else:
            check(ma<=F(44,45)*bound,"two large spins")
    # Uniform bound outside the finite check comes from the proof in the note.
    check(F(1,12) < (F(44,45)*F(8,27))**2,"all high-spin pairs")
    print("1024 ordered spin pairs through j=16 passed. Universal high-spin scalar comparison passed.")

def lattice(d,L):
    pl=[]; edges={}
    for x in product(range(L),repeat=d):
        def shifted(i):
            return x[:i]+((x[i]+1)%L,)+x[i+1:]
        for i,j in combinations(range(d),2):
            ps={(x,i),(x,j),(shifted(i),j),(shifted(j),i)}
            for e in ps: edges.setdefault(e,[]).append(len(pl))
            pl.append(ps)
    pairs=set()
    for e,idx in edges.items():
        check(len(idx)==2*(d-1),"coordination")
        for i,j in combinations(idx,2):
            check(pl[i]&pl[j]=={e},"single common edge")
            pairs.add((i,j))
    return F(len(pl),len(edges)),F(len(pairs),len(edges))

def second(d):
    z=2*(d-1)
    n0,n1=F(z,4),F(z*(z-1),2)
    for L in [6,7,8,9]:
        check(lattice(d,L)==(n0,n1),"unit cells")
    # alpha=r/3. Product weights are computed from the actual two channels.
    same=F(9,4)*w(2)/c(2)
    pair=F(0)
    for l,p,g in channels(1,1):
        pair+=2*4*p*abs(g)*(6*w(1)+w(l))/(6*c(1)+c(l))
    t=F(z,3)
    u=F(2,27)*(n0*same+n1*pair)/t**2
    check(u=={2:F(187,312),3:F(161,208)}[d],"second")
    print("d =",d," plaquettes/edge =",n0," unordered adjacent pairs/edge =",n1," u =",u)
    return u

def cert(d,r,b,N,u):
    t=F(2*(d-1),3)*r
    a=[F(0),t,u*t*t]
    C=t-(1-u)*t*t
    for j in range(3,N+1):
        sq=sum(a[i]*a[j-i] for i in range(1,j))
        discount=F(1,3*j*(j+2))
        a.append((1-discount)*sq)
        C-=discount*sq
    # Re-sum the actual truncated polynomial for C through order N.
    C_alt=sum(a)-sum(a[i]*a[j] for i in range(1,N) for j in range(1,N+1-i))
    check(C_alt==C,"subtractions")
    check(max(sum(a),t)<b<F(1,2) and C<b*(1-b),"invariant interval")
    gap=3*(1-2*b)
    print(f"d={d} r={r!s:>9} N={N:>2} b={str(b):>8}  sum={float(sum(a)):.12f}  C={float(C):.12f}  margin={float(b*(1-b)-C):.8g}  gap={gap}")
    if d==3 and r==F(1,5):
        check(b*(1-b)-C>F(1,1000000),"margin at 1/5")
    return gap

def sources():
    # Write a signed permutation SU(2) matrix by giving (column, phase mod 4)
    # for each row.  The corresponding nonzero entry is i**phase.
    # The 8 quaternion units, uniformly weighted, are the coordinate axes
    # +/-e_i on S^3. They integrate degrees <=2 in each link exactly.
    def row_matrix(flip,a,b):
        return ((flip,a%4),(1-flip,b%4))
    units=[m for k in range(4) for m in
           (row_matrix(0,k,-k),row_matrix(1,k,2-k))]
    eps=row_matrix(1,0,2)
    def mul(A,B):
        return tuple((B[j][0],(k+B[j][1])%4) for j,k in A)
    def tr(A):
        if A[0][0]: return 0
        return sum([1,0,-1,0][k] for j,k in A)
    def overlap(m):
        # H pairs (01)(23), V pairs (30)(12). These orientations give positive off-diagonal W.
        x,y,z,t=[mul(a,eps) for a in m]
        vals=[0]*4
        for i,k in product([0,1],repeat=2):
            j,p=x[i]; l,q=z[k]
            if t[l][0]==i and y[j][0]==k:
                vals[(t[l][1]+y[j][1]-p-q)%4]+=1
        check(vals[1]==vals[3],"real overlap")
        return F(vals[0]-vals[2],4)
    total=F(0); off=F(0); diag=F(0)
    for m in product(units,repeat=4):
        W=F(tr(mul(mul(m[0],m[1]),mul(m[2],m[3]))),2)
        ov=overlap(m)
        check(ov==W/2,"index contraction")
        total+=ov; diag+=W; off+=ov*W
    check(total==diag==0 and off/8**4==F(1,8),"H/V matrix")
    print("Four sources: 4096 exact quaternion tuples, <H|W|V> =",off/8**4)
    beta=F(27,20); r=F(1,512); b=beta*r
    check(beta*(1-b)>=F(4,3) and b<F(1,2),"small root")
    for e,g,delta,remainder in [(F(3,2),F(9,4),F(32,100),40),
                                 (F(3,4),F(3,2),F(49,100),14)]:
        check(1-e*(1+2*b)/g-2*b>=delta>0,"free shells")
        check(e*(2+4/delta)*beta**2<remainder,"source remainder")
    check(F(1,4)-80*r>=F(3,32),"energy splitting")
    check(-F(1,8)+68*F(1,1024)<0,"static energy difference")
    print("Four- and two-source remainder constants 40, 14 passed. Splitting and static energy difference passed.")

def main():
    cg_tests()
    sources()
    u2=second(2); u3=second(3)
    for r,b,N in [(F(3,100),F(21,500),2),(F(1,16),F(9,100),2),
                  (F(1,10),F(31,200),2),(F(3,20),F(13,50),2),
                  (F(3,16),F(77,200),2),(F(1,5),F(19,40),20),
                  (F(2001,10000),F(12,25),20)]:
        cert(3,r,b,N,u3)
    cert(2,F(21,50),F(9,20),20,u2)
    b=F(9,100)
    print("3D first band at r <= 1/16:",3*(1-2*b),3*(1+2*b),"next shell >=",F(9,2)*(1-2*b))
    check(3*(1+2*b)<F(9,2)*(1-2*b),"band separation")
    # Exact failure mode of the unscreened second-order bound at r=1/5.
    t=F(4,15)
    check(t-(1-u3)*t*t>F(1,4),"2nd-order insufficient")
    print("All finite checks passed. The analytic operator estimates require the proof in the note.")
if __name__=='__main__': main()
