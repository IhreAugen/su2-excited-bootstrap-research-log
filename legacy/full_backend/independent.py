"""Independent N=1 reconstruction. Integrates fundamental matrix entries directly."""
from collections import defaultdict, Counter
from fractions import Fraction as Q
from itertools import product
from math import comb
from su2_exact import assemble, inertia, require, shifted, torus


def lattice_2x2():
    # Vertices (x,y), x fastest. Map endpoints to edge IDs by tails, keep winding partners.
    vertices=[(0,0),(0,1),(1,0),(1,1)]
    edges=[]
    for x,y in vertices:
        edges.extend([((x,y),(1-x,y)),((x,y),(x,1-y))])
    ids={e:i for i,e in enumerate(edges)}
    faces=[]
    for x,y in vertices:
        a,b,c,d=(x,y),(1-x,y),(1-x,1-y),(x,1-y)
        faces.append([(ids[a,b],1),(ids[b,c],1),(ids[d,c],-1),(ids[a,d],-1)])
    return edges,faces


def pairings(xs):
    if not xs:
        yield []
    for i in range(1,len(xs),2):
        for a in pairings(xs[1:i]):
            for b in pairings(xs[i+1:]):
                yield [(xs[0],xs[i])]+a+b


def cup_basis(edges):
    sites=defaultdict(list)
    for e,(s,t) in enumerate(edges):
        sites[s].append(2*e); sites[t].append(2*e+1)
    out=[]
    for ns in product((0,1),repeat=len(edges)):
        act=[[p for p in site if ns[p//2]] for site in sites.values()]
        if any(len(v)%2 for v in act):
            continue
        for diagrams in product(*(pairings(v) for v in act)):
            pairs=sum(diagrams,[]); entries={}
            for bits in product((0,1),repeat=len(pairs)):
                key=[0]*(2*len(edges)); coeff=1
                for bit,(i,j) in zip(bits,pairs):
                    key[i]=bit
                    if i%2==j%2:
                        key[j]=1-bit; coeff*=1-2*bit
                    else:
                        key[j]=bit
                entries[tuple(key)]=Q(coeff)
            out.append((ns,entries))
    return out


def gram_cell(ns,u,v):
    return sum(vi*u.get(key,0) for key,vi in v.items()) * Q(1,2**sum(ns))


def direct_face(ns,v,ms,w,face):
    """The two factors are bra w, ket v. Integral is normalized Haar on each edge."""
    touched={e for e,s in face}; other=[e for e in range(len(ns)) if e not in touched and ns[e]]
    if any((n^m) != (e in touched) for e,(n,m) in enumerate(zip(ns,ms))):
        return Q(0)
    def out_key(k):
        return tuple(k[2*e:2*e+2] for e in other)
    grp=defaultdict(list)
    for kw,cw in w.items():
        grp[out_key(kw)].append((kw,cw))
    total=Q(0)
    for kv,cv in v.items():
        for kw,cw in grp.get(out_key(kv),()):
            step=[]; sign=1
            for e,orient in face:
                if ns[e]:
                    i,j=kv[2*e:2*e+2]; a,b=1-i,1-j
                    sign*=1 if i==j else -1
                else:
                    a,b=kw[2*e:2*e+2]
                if orient<0:
                    if a==b:
                        a,b=1-a,1-b
                    else:
                        sign=-sign
                step.append((a,b))
            if all(step[i][1]==step[(i+1)%len(step)][0] for i in range(len(step))):
                total+=cv*cw*sign
    return total * Q(1,2**(1+len(other)+len(face)))


def direct_pencil(basis,faces,r):
    n=len(basis); G=[[Q(0)]*n for _ in basis]; H=[[Q(0)]*n for _ in basis]
    for j,(ns,v) in enumerate(basis):
        for i in range(j+1):
            ms,w=basis[i]
            g=gram_cell(ns,v,w) if ns==ms else Q(0)
            h=g*Q(3*sum(ns),4) - r*sum(direct_face(ns,v,ms,w,face) for face in faces)
            G[i][j]=G[j][i]=g; H[i][j]=H[j][i]=h
    return G,H


def tail_certificate(r,ell,s,U,Lambda):
    # Whole Q complement Sylvester, using T_Q >= 2, ||V|| <= 4r and E0 <= U <= 0.
    v=4*r; t0=v/(2-v-U); tL=v/(2-v-U-Lambda)
    require(2-v-U-Lambda>0 and 0<=t0<1 and 0<=tL<1,'tail denominator')
    eps0=v*t0/(1-t0*t0); eps1=(2*Lambda*tL**2+v*tL)/(1-tL*tL)
    d0=U-ell+eps0; lo=s-2*U-eps0-eps1; hi=Lambda-2*d0
    return dict(t0=t0,tLambda=tL,epsilon0=eps0,epsilon1=eps1,d0=d0,low=lo,high=hi,B_L=min(lo,hi))


def run():
    import json,time,resource
    from pathlib import Path
    start=time.perf_counter(); r=Q(1,200)
    edges,faces=lattice_2x2(); require((edges,faces)==torus(2,2),'periodic geometry')
    G,H,basis=assemble(edges,faces,1,r)
    cert=json.loads(Path(__file__).with_name('torus_2d_L2_certificate.json').read_text())
    require((cert['d'],cert['L'],cert['N'],Q(cert['r']))==(2,2,1,r),'stored geometry mismatch')
    require(cert['edges']==[[list(x),list(y)] for x,y in edges] and cert['faces']==[[list(k) for k in f] for f in faces],'stored incidence')
    def verify_sparse(raw,M):
        seen=set()
        for i,j,q in raw:
            require(0<=i<len(M) and 0<=j<len(M) and (i,j) not in seen and M[i][j]==Q(q) and Q(q)!=0,'invalid stored sparse matrix')
            seen.add((i,j))
        require(len(seen)==sum(bool(x) for row in M for x in row),'missing stored matrix entry')
    verify_sparse(cert['G'],G); verify_sparse(cert['H'],H)
    require(cert['basis_labels']==[list(ns) for ns,v in basis] and cert['dimension']==len(basis),'basis metadata')
    A,B=direct_pencil(basis,faces,r)
    require(A==G and B==H,'independent complete-Haar reconstruction mismatch')
    cup=cup_basis(edges); require(Counter(ns for ns,_ in cup)==Counter(ns for ns,_ in basis),'vertex multiplicity mismatch')
    A,B=direct_pencil(cup,faces,r); require(inertia(A)==(0,0,len(G)),'independent pairings linearly dependent')
    cut0,cut1,high0,high1=Q(-159,13107200),Q(3932129,2621440),Q(-1,1638400),Q(4915199,3276800)
    checks={}; n=len(basis)
    for t,neg_expect in [(cut0,0),(high0,1),(cut1,1),(high1,2)]:
        count=inertia(shifted(A,B,t)); require(count[0]==neg_expect if neg_expect<2 else count[0]>=neg_expect,f'independent lower/upper inertia {t}: {count}')
        checks[str(t)]=count
    # Trial constant + (r/3) sum of normalized Wp. On this square torus all four
    # faces have distinct edge support, ||Wp||²=1/4, T Wp=3 Wp, <F³>=0 by parity.
    U=-r*r/3/(1+r*r/9)
    v0=[Q(0)]*n; v0[0]=1
    for j,(ns,_) in enumerate(basis):
        if any(set(e for e,s in face)==set(i for i,p in enumerate(ns) if p) for face in faces):
            v0[j]=-Q(1,3)*H[j][0] # basis norm is 1 on a single elementary loop
    # A rank-one rational dual on the *entire* capped-occupancy Ky Fan cone.
    def verify_rank_one(G,H,coefs):
        gv=[sum(d*x for d,x in zip(coefs,row)) for row in G]
        norm=sum(d*x for d,x in zip(coefs,gv))
        z=cut1-cut0
        require(norm>0 and z>=0,'indefinite dual correction')
        residual=[[H[i][j]-cut1*G[i][j]+z*gv[i]*gv[j]/norm
                   for j in range(n)] for i in range(n)]
        count=inertia(residual)
        require(count[0]==0,'rank-one global dual not feasible')
        return count
    require(dict((i,Q(x)) for i,x in cert['phi_raw'])=={i:c for i,c in enumerate(v0) if c},'saved trial mismatch')
    require(Q(cert['dual_y'])==cut1 and Q(cert['dual_z'])==cut1-cut0 and Q(cert['ell_A'])==cut0 and
            Q(cert['s_A'])==cut0+cut1 and Q(cert['U'])==U and Q(cert['Lambda'])==Q(3,2),'saved scalar mismatch')
    ranks=verify_rank_one(G,H,v0)
    u=[Q(0)]*n
    u[0]=1
    for j,(ns,_) in enumerate(cup):
        if sum(ns)==4 and any(set(e for e,s in face)=={i for i,v in enumerate(ns) if v} for face in faces):
            u[j]=-B[j][0]/3
    require(verify_rank_one(A,B,u)==ranks,'independent full dual residual mismatch')
    def quad(M):
        return sum(c*d*x for c,row in zip(v0,M) for d,x in zip(v0,row))
    require(quad(H)/quad(G)==U,'independent normalized trial energy')
    tail=tail_certificate(r,cut0,cut0+cut1,U,Q(3,2))
    require(tail['B_L']>Q(149,100),'certified torus gap too small')
    print(json.dumps(dict(case='periodic_2d_L2_original',L=2,d=2,r=r,N=1,Lambda=Q(3,2),U=U,
        s_A=cut0+cut1,ell_A=cut0,**tail,dimension=n,nonzero_H=sum(bool(v) for row in H for v in row),
        dual_cone='full trace=2 capped occupancy; explicit Z=zP_trial',dual_y=cut1,dual_z=cut1-cut0,dual_PSD_inertia=ranks,dual_trace_residual=0,
        matrix_entries_verified=n*n,independent_cup_inertias=checks,
        wall_sec=time.perf_counter()-start,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),default=str))

if __name__=='__main__':
    run()
