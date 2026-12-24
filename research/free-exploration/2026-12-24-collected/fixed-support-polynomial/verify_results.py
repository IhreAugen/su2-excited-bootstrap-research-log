#!/usr/bin/env python3
"""Replay the delivered infinite-spectrum and moment certificates exactly.

Standard library only. Does not rerun an eigensolver, optimization, or search.
Usage: python verify_results.py results/certificate.json
"""
from fractions import Fraction as F
import argparse
import json
from pathlib import Path
from time import perf_counter

from spectral_cert import certify_moments, sturm_count, outward_decimal_interval
from moment_cert import certify_ritz_lower_box, fixed_polynomial_box_certificate


def require(ok,message):
    if not ok: raise ArithmeticError(message)


def pair(v): return tuple(F(x) for x in v)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('certificate',nargs='?',default='results/certificate.json')
    args=ap.parse_args()
    start=perf_counter()
    data=json.loads(Path(args.certificate).read_text())
    require(data['format_version']==1,'unsupported format')
    r=F(data['r']);require(r==1,'this delivered experiment uses r=1')
    spectra={}
    for s in data['spectra']:
        n=s['N'];c=F(n*(n+2))-abs(r)
        require(F(s['tail_lower'])==c,'tail comparison constant')
        diag=[F(i*(i+2)) for i in range(n)]
        for key,dd in [('finite_energies',diag),('lower_model_energies',diag+[c])]:
            for k,iv in enumerate(s[key]):
                lo,hi=pair(iv)
                require(lo<hi,'eigenvalue interval order')
                require(sturm_count(dd,r*r/4,lo)<=k,'lower Sturm endpoint')
                require(sturm_count(dd,r*r/4,hi)>=k+1,'upper Sturm endpoint')
        en=[pair(v) for v in s['energies']]
        for k,(lo,hi) in enumerate(en):
            blo,bhi=pair(s['lower_model_energies'][k])
            alo,ahi=pair(s['finite_energies'][k])
            require(bhi<c,'relevant comparison eigenvalue is below the tail')
            require((lo,hi)==(blo,ahi),'infinite energy enclosure reconstruction')
            require(F(s['energy_truncation_upper'][k])==ahi-blo,
                    'finite-energy truncation bound')
        require(pair(s['gap'])==(en[1][0]-en[0][1],en[1][1]-en[0][0]),
                'gap enclosure reconstruction')
        spectra[n]=s
    require(pair(data['reference_gap'])==pair(spectra[32]['gap']),'reference gap')
    E1_lower=F(data['moment_E1_lower'])
    require(E1_lower==pair(spectra[24]['energies'][1])[0],'certified absolute E1 input')
    box=[pair(v) for v in data['moment_box']]
    q=[F(x) for x in data['ground_trial_vector']]
    cm=certify_moments(q,r=r,E1_lower=E1_lower,
                       max_order=len(box)-1,sqrt_digits=110)
    require(box[0]==(F(1),F(1)),'exact normalization m0=1')
    for (a,b),m in zip(box[1:],cm['moments'][1:]):
        require(a<=m-cm['radius'] and b>=m+cm['radius'],
                'provided box must contain the exact residual-derived moment interval')
    for rc in data['ritz_certificates']:
        k=rc['degree'];lo,hi=F(rc['lower']),F(rc['upper'])
        coeff=[F(c) for c in rc['coefficients']]
        require(len(coeff)==k+1,'polynomial coefficient count')
        lower=certify_ritz_lower_box(lo,box[:2*k+1])
        upper=fixed_polynomial_box_certificate(coeff,box[:2*k+1])
        require(lower['certified'],'Ritz lower enclosure')
        require(upper['certified'] and upper['upper']<=hi,'fixed-probe upper enclosure')
        require(lo<hi,'Ritz enclosure order')
    # A failed upper must be rejected; this is a targeted direction check.
    require(not fixed_polynomial_box_certificate([0,1],box[:3],upper=2)['certified'],
            'incorrect gap bound was accepted')
    gap=outward_decimal_interval(pair(data['reference_gap']),places=50)
    print(json.dumps({'status':'PASS','exact_arithmetic':'fractions.Fraction',
                      'spectral_truncations_verified':sorted(spectra),
                      'polynomial_degrees_verified':len(data['ritz_certificates']),
                      'infinite_gap_interval_outward_rounded':gap,
                      'physical_full_lattice_vacuum_SDP_run':False,
                      'seconds':perf_counter()-start},indent=2))


if __name__=='__main__': main()
