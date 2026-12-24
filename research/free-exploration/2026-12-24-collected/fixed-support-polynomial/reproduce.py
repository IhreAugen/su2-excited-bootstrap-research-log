#!/usr/bin/env python3
"""Reproduce, certify, and benchmark fixed-support polynomial excitations.

Run: python reproduce.py --out results
Only numpy, scipy, mpmath and matplotlib are required for the full experiment.
The saved exact certificates can be checked with standard-library Python only
by running verify_results.py results/certificate.json.
"""
from __future__ import annotations
import argparse
import csv
from fractions import Fraction as F
import json
from pathlib import Path
import platform
import statistics
import sys
from time import perf_counter

import mpmath as mp
import numpy as np
import scipy
from scipy.linalg import eigh_tridiagonal

from model import (algebra_checks, direct_ritz_check, moments_from_vector,
                   mp_spectrum, mp_value, rational_coefficients, ritz)
from spectral_cert import (certify_moments, certify_spectrum,
                            rational_ground_vector, decimal_string)
from moment_cert import (certify_ritz_lower_box,
                          fixed_polynomial_box_certificate, jsonable,
                          self_test as adapter_self_test)


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def ceiling(q):
    return -((-q.numerator) // q.denominator)


def round_upper(q, places=38):
    grid = 10**places
    return F(ceiling(q*grid), grid)


def compact_box(moments, radius, places=65):
    """Smaller exact decimal rationals, with outward rounding accounted for."""
    grid = 10**places
    delta = F(ceiling(radius*grid)+1, grid)
    out = [(F(1),F(1))]
    for m in moments[1:]:
        c = F((m*grid).numerator // (m*grid).denominator, grid)
        out.append((max(F(-1),c-delta),min(F(1),c+delta)))
        require(out[-1][0] <= m-radius and out[-1][1] >= m+radius,
                "compact box must contain the residual-derived interval")
    return out


def write_csv(path, rows):
    if not rows:
        return
    with path.open("w",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def save_json(path, data):
    path.write_text(json.dumps(jsonable(data),indent=2,ensure_ascii=False)+"\n",
                    encoding="utf-8")


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",default="results")
    ap.add_argument("--max-degree",type=int,default=12)
    ap.add_argument("--dps",type=int,default=90)
    ap.add_argument("--spectral-digits",type=int,default=180)
    ap.add_argument("--skip-coupling-scan",action="store_true")
    args=ap.parse_args()
    if not 1 <= args.max_degree <= 12:
        ap.error("this delivered validation covers degrees 1..12")
    if args.dps < 75 or args.spectral_digits < 60:
        ap.error("use at least --dps 75 and --spectral-digits 60")
    out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
    mp.mp.dps=args.dps
    start=perf_counter()
    checks={"algebra":algebra_checks(max(12,args.max_degree)),
            "sdp_adapter":adapter_self_test()}
    print("Exact algebra and SDP adapter checks passed.",flush=True)
    spectra=[];truncation=[]
    for n in [8,12,16,24,32]:
        spec=certify_spectrum(N=n,digits=args.spectral_digits)
        spectra.append(spec)
        vec=rational_ground_vector(N=n,digits=90)
        mom=certify_moments(vec,E1_lower=spec['energies'][1][0],
                            max_order=2,sqrt_digits=110)
        truncation.append({"N":n,"E0_truncation_upper":decimal_string(spec['energy_truncation_upper'][0],12),
                           "E1_truncation_upper":decimal_string(spec['energy_truncation_upper'][1],12),
                           "gap_interval_width":decimal_string(spec['gap'][1]-spec['gap'][0],12),
                           "moment_radius":decimal_string(mom['radius'],12),
                           "spectral_seconds":spec['seconds']})
        print("N =",n,"gap interval width",truncation[-1]['gap_interval_width'],flush=True)
    best=spectra[-1]
    reference=sum(best['gap'],F(0))/2
    ref=mp_value(reference)
    vec=rational_ground_vector(N=24,digits=90)
    cm=certify_moments(vec,E1_lower=spectra[-2]['energies'][1][0],
                       max_order=2*args.max_degree,sqrt_digits=110)
    box=compact_box(cm['moments'],cm['radius'])
    # Independent floating tridiagonal and high-precision dense diagonalization.
    independent=[]
    for n in [24,32]:
        nd=np.arange(n,dtype=float)
        ef=eigh_tridiagonal(nd*(nd+2),np.full(n-1,-.5),eigvals_only=True)
        eh,vh=mp_spectrum(n)
        independent.append({"N":n,"scipy_gap":float(ef[1]-ef[0]),
                            "mpmath_gap":mp.nstr(eh[1]-eh[0],args.dps-10)})
        require(abs(float(ef[1]-ef[0])-float(ref))<2e-12,"independent scipy spectrum")
        require(abs(eh[1]-eh[0]-ref)<mp.mpf('1e-65'),"independent mpmath spectrum")
    dc=direct_ritz_check(vh,1,min(6,args.max_degree))
    require(dc['gram_error']<mp.mpf('1e-65') and dc['dirichlet_error']<mp.mpf('1e-65'),
            "direct-state and moment-form matrices disagree")
    checks['direct_state_comparison']={k:mp.nstr(v,10) for k,v in dc.items()}
    rows=[];ritz_certs=[];coefficients={}
    previous=None
    for k in range(1,args.max_degree+1):
        then=perf_counter()
        rr=ritz(cm['moments'],k,'character')
        seconds=perf_counter()-then
        mono=ritz(cm['moments'],k,'monomial')
        require(abs(rr['value']-mono['value'])<mp.mpf('1e-65'),"basis-invariant Ritz value")
        c=rational_coefficients(rr['coefficients'],50)
        coefficients[k]=c
        certificate=fixed_polynomial_box_certificate(c,box[:2*k+1])
        require(certificate['certified'],"fixed-probe box certificate failed")
        upper=round_upper(certificate['upper'])
        unit=F(1,10**40)
        lower=F(int(mp.floor(rr['value']*10**40)),10**40)-2*unit
        lower_cert=certify_ritz_lower_box(lower,box[:2*k+1])
        require(lower_cert['certified'],"Ritz-value lower enclosure failed")
        require(upper > best['gap'][1],"probe upper must exceed certified single-plaquette gap")
        if previous is not None:
            require(upper < previous,"nested-degree improvement unexpectedly lost")
        previous=upper
        excess_lo=lower-best['gap'][1]
        excess_hi=upper-best['gap'][0]
        row={"degree":k,"moments":2*k,"ritz":mp.nstr(rr['value'],42),
             "certified_ritz_lower":decimal_string(lower,44),
             "certified_probe_upper":decimal_string(upper,44),
             "excess_lower":decimal_string(excess_lo,14),
             "excess_upper":decimal_string(excess_hi,14),
             "relative_excess":mp.nstr((rr['value']-ref)/ref,10),
             "condition_monomial":mp.nstr(mono['condition'],12),
             "condition_character":mp.nstr(rr['condition'],12),
             "ritz_seconds_90dps":seconds,
             "two_dense_float64_matrices_bytes":16*k*k,
             "moment_lmi_order":k+1,"localizing_lmi_order":k}
        rows.append(row)
        ritz_certs.append({"degree":k,"coefficients":c,"lower":lower,"upper":upper})
        print("k =",k,"Ritz",mp.nstr(rr['value'],20),"excess",row['excess_upper'],flush=True)
    # Deliberately broaden certified moment boxes to measure input accuracy cost.
    uncertainty=[]
    for exponent in [4,6,8,10,12,14]:
        epsilon=F(1,10**exponent)
        wide=[(F(1),F(1))]+[(a-epsilon,b+epsilon) for a,b in box[1:]]
        best_upper=None
        for k in range(1,args.max_degree+1):
            cc=fixed_polynomial_box_certificate(coefficients[k],wide[:2*k+1])
            u=cc['upper']
            if u is not None:
                best_upper=u if best_upper is None else min(best_upper,u)
            uncertainty.append({"epsilon":str(float(epsilon)),"degree":k,
                                "certified":cc['certified'],
                                "fixed_probe_upper":decimal_string(u,25) if u is not None else "",
                                "excess":decimal_string(u-best['gap'][0],12) if u is not None else "",
                                "best_through_degree":decimal_string(best_upper,25) if best_upper is not None else ""})
    coupling=[]
    if not args.skip_coupling_scan:
        for r in [F(0),F(1,4),F(1),F(4),F(16),F(64)]:
            e,v=mp_spectrum(48,r)
            mm=moments_from_vector(v,2*min(args.max_degree,8))
            for k in [1,2,3,4,6,8]:
                if k>args.max_degree: continue
                rr=ritz(mm,k)
                coupling.append({"r":str(r),"N":48,"degree":k,
                                 "gap_numerical":mp.nstr(e[1]-e[0],28),
                                 "ritz_numerical":mp.nstr(rr['value'],28),
                                 "relative_excess_numerical":mp.nstr((rr['value']-e[1]+e[0])/(e[1]-e[0]),12),
                                 "condition_character":mp.nstr(rr['condition'],10),
                                 "status":"numerical scan; only r=1 has full delivered exact certificates"})
            print("Coupling scan r =",r,"done.",flush=True)
    summary={"model":"infinite one-plaquette SU(2) class-function operator h-rW",
             "r":"1","normalization":"h_n=n(n+2); W_(n,n+1)=1/2",
             "source_commit":"5dcf736de14a2001aaab8cbc532b6f4091b1f204",
             "max_degree":args.max_degree,"dps":args.dps,
             "reference_gap_60_digits":decimal_string(reference,60),
             "reference_gap_interval":best['gap'],"moment_radius":cm['radius'],
             "independent_diagonalizations":independent,"checks":checks,
             "rows":rows,"truncation":truncation,
             "physical_full_lattice_vacuum_SDP_run":False,
             "versions":{"python":sys.version.split()[0],"numpy":np.__version__,
                         "scipy":scipy.__version__,"mpmath":mp.__version__,
                         "platform":platform.platform()},
             "elapsed_seconds_before_plot":perf_counter()-start}
    cert={"format_version":1,"model":"H_nn=n(n+2), H_n,n+1=-r/2, n>=0",
          "r":F(1),"spectra":spectra,"reference_gap":best['gap'],
          "ground_trial_vector":vec,"moment_E1_lower":spectra[-2]['energies'][1][0],
          "moment_box":box,"ritz_certificates":ritz_certs}
    write_csv(out/'degree_scan.csv',rows)
    write_csv(out/'truncation.csv',truncation)
    write_csv(out/'moment_uncertainty.csv',uncertainty)
    write_csv(out/'coupling_scan.csv',coupling)
    save_json(out/'summary.json',summary)
    save_json(out/'certificate.json',cert)
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
        fig,axes=plt.subplots(1,3,figsize=(14,4),constrained_layout=True)
        ks=[row['degree'] for row in rows]
        axes[0].semilogy(ks,[float(row['excess_upper']) for row in rows],'o-',color='#156c8c')
        axes[0].set(xlabel='Polynomial degree k',ylabel='Certified upper minus exact gap',title='One plaquette, r = 1')
        axes[1].semilogy(ks,[float(row['condition_monomial']) for row in rows],'o-',label='Monomials')
        axes[1].semilogy(ks,[float(row['condition_character']) for row in rows],'s-',label='SU(2) characters')
        axes[1].set(xlabel='Polynomial degree k',ylabel='Condition number of S',title='Same trial space, different basis')
        axes[1].legend()
        for exponent in [6,10,14]:
            points=[v for v in uncertainty if v['epsilon']==str(float(F(1,10**exponent)))]
            axes[2].semilogy([v['degree'] for v in points],[float(v['excess']) for v in points],
                             'o-',label=f'moment error 1e-{exponent}')
        axes[2].set(xlabel='Polynomial degree k',ylabel='Certified box upper minus gap',title='Moment precision creates a floor')
        axes[2].legend()
        for ax in axes: ax.grid(alpha=.18)
        fig.savefig(out/'precision_cost.png',dpi=180)
        fig.savefig(out/'precision_cost.pdf')
        plt.close(fig)
    except ImportError:
        print('matplotlib unavailable; data and certificates were still written.',flush=True)
    print('Finished in',round(perf_counter()-start,2),'seconds. Outputs:',out.resolve(),flush=True)


if __name__=='__main__':
    main()
