import argparse
from fractions import Fraction as Q
import json, resource, time
from su2_exact import assemble, bracket, inertia, kyfan, physical_basis, require, shifted, square, torus, validate, vertex_basis

def record(label,data):
    print(json.dumps({'case':label,**data},default=str,ensure_ascii=False),flush=True)

def same_matrix(a,b):
    return a==b

def energy(G,H,v):
    def f(a):
        return sum(c*x*d for c,row in zip(v,a) for x,d in zip(row,v))
    return f(H)/f(G)

def main():
    p=argparse.ArgumentParser(); p.add_argument('--torus2',action='store_true'); a=p.parse_args()
    r=Q(1,200)
    for N in (1,2,3):
        t=time.perf_counter(); edges,faces=square(); G,H,basis=assemble(edges,faces,N,r)
        I=[[Q(i==j) for j in range(N+1)] for i in range(N+1)]
        T=[[Q(i*(i+2)) if i==j else -r/2 if abs(i-j)==1 else Q(0) for j in range(N+1)] for i in range(N+1)]
        require(G==I and H==T,'independent SU(2) character Hamiltonian mismatch')
        ints,ell,s=kyfan(G,H,edges,faces,N,r)
        U=energy(G,H,[1,r/6]+[0]*(N-1))
        record('open_square',{'N':N,'r':r,'physical_dimension':len(G),'G':G,'H':H,'eigenvalue_brackets':ints,
                              'ell_A':ell,'s_A':s,'U_original':U,'exact_character_match':True,
                              'wall_sec':time.perf_counter()-t,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss})
    t=time.perf_counter(); ed=[(0,1)]*4; G,H,basis=assemble(ed,[],1,r)
    sub=[i for i,(ns,v) in enumerate(basis) if ns==(1,)*4]
    require(len(G)==11 and len(sub)==4,'dipole invariant multiplicity mismatch')
    expected=[Q(0)]+[Q(3,2)]*6+[Q(3)]*4
    require(all(H[i][j]==expected[j]*G[i][j] for i in range(11) for j in range(11)), 'dipole electric eigenvalues mismatch')
    record('four_parallel_oriented_edges',{'N':1,'dimension':len(G),'all_spin_half_multiplicity':len(sub),
                  'gram_block':[[G[i][j] for j in sub] for i in sub],'wall_sec':time.perf_counter()-t})
    edges,fs=torus(6,3)
    try:
        physical_basis(edges,1,max_labels=100000)
    except ValueError as exc:
        record('cubic_periodic_L6_preflight',{'L':6,'edges':len(edges),'faces':len(fs),'N':1,'stop':str(exc)})
    else:
        raise ValueError('missing workload guard')
    if a.torus2:
        e,f=torus(2,2); t=time.perf_counter(); G,H,basis=assemble(e,f,1,r)
        record('square_periodic_L2_assembly',{'L':2,'d':2,'r':r,'N':1,'edges':len(e),'faces':len(f),'dimension':len(G),
                   'nnz_H':sum(bool(x) for row in H for x in row),'wall_sec':time.perf_counter()-t,
                   'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss})
        t=time.perf_counter(); ints,ell,s=kyfan(G,H,e,f,1,r,steps=19)
        record('square_periodic_L2_kyfan',{'eigenvalue_brackets':ints,'ell_A':ell,'s_A':s,
               'wall_sec':time.perf_counter()-t,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss})

if __name__=='__main__':
    main()
