"""One entry point for an infinite-lattice SU(2) gap enclosure and its Ky Fan recipe."""
from argparse import ArgumentParser
from fractions import Fraction as F
from math import ceil
from pathlib import Path
import json
import subprocess
import sys
from certificate import enclosure, encode, require

HERE=Path(__file__).resolve().parent
def compiler_plan(L,r,tau,eta,m0):
    n=3*L**3; rho=128*r/3; p=16*r/(1-rho)
    m=max(3,m0)
    while n*p*rho**m>eta:
        m+=1
    size=ceil(n*p)
    K=6*size+16
    while F(2)**(2*size-K)>eta or F(2)**(2+2*size-2*K)>eta:
        K+=1
    j=0; fg=fw=F(1)
    while True:
        j+=1; c=F(j*(j+2),4);fg*=4*r/c
        if c>4:fw=min(1,4*r*fw/(c-4))
        if n*fg**2>=1 or n*fw**2>=1:continue
        eg=2*r*n*fg/(1-n*fg**2);ew=(8*n*fw**2+2*r*n*fw)/(1-n*fw**2)
        if max(eg,ew)<=eta:break
    B=min(tau-(10+2*tau)*eta,4-8*eta)
    return dict(L=L,m=m,K=K,N=max(m*K,j-1),N_tail=j-1,Lambda=4,tau=tau,
                eta=eta,eps0_ceiling=eg,eps1_ceiling=ew,B_lower=B,
                construction="c_m=-Haar(Gamma(F_m)); phi=T_K(F_m)/norm; U=<phi,G phi>; ell_A=c_m-eta; y=c_m+tau-(2+tau)*eta; s_A=2y-tau",
                status="symbolic finite construction; high-order U not expanded")

def main():
    p=ArgumentParser()
    p.add_argument("--r",required=True,type=F)
    p.add_argument("--epsilon",required=True,type=F)
    p.add_argument("--plan-L",type=int,help="also evaluate the finite-dual size and error recipe at a single sufficient L")
    p.add_argument("--max-stage",type=int,help="optional resource limit on the general Schur search")
    args=p.parse_args();r=args.r; eps=args.epsilon
    require(eps>0 and 0<r<=F(1,64),"parameter range")
    require(args.max_stage is None or args.max_stage>=1,"positive search cap")
    a=enclosure(r); analytic_floor=a["original_dual"]
    if a["upper"]-analytic_floor<=eps:
        tau=analytic_floor+16*r**4
        eta=r**4
        require(tau<=3,"specialized certificate has tau<=3")
        L0=6; m0=3
        res=dict(status="certified",source="45-order parity selection and global Schur bound",r=r,
                 physical_GNS_lower=a["lower"],upper=a["upper"],original_dual_floor=analytic_floor,
                 certificate_width=a["upper"]-analytic_floor,L0=L0,eta=eta,
                 uniform_tau=tau,local_weight=a.get("W_weight"))
    else:
        cmd=[sys.executable,"-O","-B","-S",str(HERE.parent/"linked_supplement"/"gap_oracle.py"),
             "--r",str(r),"--epsilon",str(eps/2)]
        if args.max_stage:cmd+=["--max-stage",str(args.max_stage)]
        run=subprocess.run(cmd,capture_output=True,text=True)
        if run.returncode:
            if run.returncode==2 and run.stdout.strip():
                obj=json.loads(run.stdout)
                require(obj.get("status")=="incomplete","unexpected oracle stop")
                print(json.dumps(dict(status="incomplete",requested_width=str(eps),
                                      existing_analytic_lower=str(analytic_floor),existing_analytic_upper=str(a["upper"]),search=obj)))
                return 2
            raise RuntimeError(run.stderr or "oracle failed")
        rec=json.loads(run.stdout)
        tau=F(rec["lower"]); v=F(rec["upper"])
        eta=min(F(1,64),eps/64)
        floor=min(tau-(10+2*tau)*eta,4-8*eta)
        require(v-floor<=eps and 0<floor<=tau,"energy budget exhausted")
        L0=rec["all_periodic_tori_minimum_sufficient_L"]
        m0=rec["lower_record"]["witness"]["order"]
        res=dict(status="certified",source="connected Schur exclusion and winding",r=r,
                 physical_GNS_lower=tau,upper=v,original_dual_floor=floor,
                 certificate_width=v-floor,L0=L0,eta=eta,uniform_tau=tau,oracle=rec)
    if args.plan_L is not None:
        require(args.plan_L>=L0,"chosen L below certified range")
        res["one_member"]=compiler_plan(args.plan_L,r,tau,eta,m0)
        require(res["one_member"]["B_lower"]>=res["original_dual_floor"],"rank-one compiler budget")
    print(json.dumps(res,default=encode,indent=2))
    return 0

if __name__=="__main__":
    sys.exit(main())
