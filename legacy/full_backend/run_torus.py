"""Produce an exact finite cubic/square torus Ky Fan lower-bound record."""
import argparse, json, resource, time
from fractions import Fraction as Q
from su2_exact import assemble, kyfan, require, torus

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--L',type=int,required=True)
    p.add_argument('--d',type=int,default=3)
    p.add_argument('--N',type=int,required=True)
    p.add_argument('--r',type=Q,required=True)
    p.add_argument('--steps',type=int,default=24)
    p.add_argument('--max-labels',type=int,default=100000)
    p.add_argument('--max-coefficients',type=int,default=2000000)
    args=p.parse_args()
    require(args.r>=0 and args.steps>0,'r or root isolation steps invalid')
    start=time.perf_counter(); e,f=torus(args.L,args.d)
    G,H,b=assemble(e,f,args.N,args.r,args.max_labels,args.max_coefficients)
    ints,ell,s=kyfan(G,H,e,f,args.N,args.r,args.steps)
    print(json.dumps(dict(L=args.L,d=args.d,r=args.r,N=args.N,edges=len(e),faces=len(f),
        dimension=len(G),ell_A=ell,s_A=s,U_original=0,eigenvalue_ranges=ints,
        method='exact rational inertia of complete physical generalized pencil',
        wall_sec=time.perf_counter()-start,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),default=str))

if __name__=='__main__':
    main()
