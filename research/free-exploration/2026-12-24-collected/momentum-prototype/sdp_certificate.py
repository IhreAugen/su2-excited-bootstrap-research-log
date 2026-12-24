"""Exact rational checker for upper supports of vacuum moment SDP relaxations.
No SDP solver needed for verification. A solver can propose Z,u; rationalize and
check them here. Only affine real forms are accepted; realify complex blocks.
All unknown moments must have supplied independently justified box bounds.
"""
from fractions import Fraction as Q

def rat(x):
    if isinstance(x,float): raise TypeError('Use integers, Fraction or decimal strings, not floats')
    return Q(x)
def matrix(M): return [[rat(v) for v in row] for row in M]
def psd(M):
    M=matrix(M); n=len(M)
    if any(len(row)!=n for row in M) or any(M[i][j]!=M[j][i] for i in range(n) for j in range(n)): return False
    # Exact Schur-complement elimination, including singular cases.
    while M:
        if M[0][0]<0: return False
        if M[0][0]==0:
            if any(M[0]): return False
            M=[row[1:] for row in M[1:]]; continue
        M=[[M[i][j]-M[i][0]*M[0][j]/M[0][0] for j in range(1,len(M))] for i in range(1,len(M))]
    return True

def inner(A,B):
    if len(A)!=len(B) or any(len(a)!=len(b) for a,b in zip(A,B)): raise ValueError('matrix dimension')
    return sum((rat(a)*rat(b) for ra,rb in zip(A,B) for a,b in zip(ra,rb)),Q(0))

def upper_support(objective,blocks,eqs,box,duals,multipliers):
    """objective = [c0,c1,...,cn] ; M_b(y)=blocks[b][0]+sum y_i blocks[b][i+1].
    eqs rows = [-rhs,a1,...,an] meaning row dot (1,y)=0.
    box = [(lo,hi)] per moment, independently valid; duals PSD; u unrestricted.
    Returns exact upper bound on objective over this relaxation.
    Identity: obj + sum <Z,M> + sum u*eq = affine residual R(y).
    obj <= R(y) <= max_box R, so floating dual equality errors can be absorbed.
    """
    n=len(box); c=list(map(rat,objective)); assert len(c)==n+1
    assert len(blocks)==len(duals) and len(eqs)==len(multipliers)
    for B,Z in zip(blocks,duals):
        if not psd(Z): raise ValueError('dual not PSD')
        assert len(B)==n+1
        for i,M in enumerate(B): c[i]+=inner(Z,M)
    for a,u in zip(eqs,multipliers):
        assert len(a)==n+1
        for i,x in enumerate(a): c[i]+=rat(u)*rat(x)
    ub=c[0]
    for a,(l,h) in zip(c[1:],box):
        l,h=rat(l),rat(h); assert l<=h
        ub+=max(a*l,a*h)
    return ub

def demo():
    # Exactly solvable free momentum block for one polarization: y=(S,D),
    # physical constraints S=1/4,D=3/4. This is a checker unit test, not an interacting SDP.
    # Nonzero dual on scalar PSD constraint 1/4-S >= 0 is not needed here;
    # use S-1/4>=0 to certify a positive covariance and both equalities to bound D-3S.
    block=[[[Q(-1,4)]],[[1]],[[0]]]
    eqs=[[Q(-1,4),1,0],[Q(-3,4),0,1]]; box=[(0,1),(0,1)]
    smin=-upper_support([0,-1,0],[block],eqs,box,[[[1]]],[0,0])
    residual=upper_support([0,-3,1],[block],eqs,box,[[[0]]],[3,-1])
    assert smin==Q(1,4) and residual==0
    assert psd([[1,1],[1,1]]) and not psd([[0,1],[1,1]])
    print('exact SDP dual checker: S >=',smin,'; D-3S <=',residual)
if __name__=='__main__': demo()
