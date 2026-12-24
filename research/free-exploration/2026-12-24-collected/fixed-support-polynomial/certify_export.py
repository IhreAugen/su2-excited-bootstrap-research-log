#!/usr/bin/env python3
"""Check externally exported vacuum-moment boxes or rational SDP duals.

The input region must already be proved to contain the physical vacuum.
This checks the bound's implication from that input, not physical completeness.
Usage: python certify_export.py examples/moments_k3.json
"""
import argparse
from fractions import Fraction
import json
from pathlib import Path
from moment_cert import fixed_polynomial_box_certificate, verify_sdp_dual, jsonable
from spectral_cert import decimal_string, outward_decimal_interval


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input')
    args=ap.parse_args()
    data=json.loads(Path(args.input).read_text())
    if data['kind']=='fixed_polynomial':
        result=fixed_polynomial_box_certificate(data['coefficients'],
                     data['moment_intervals'],upper=data.get('upper'))
        if result['upper'] is not None:
            result['upper_decimal_rounded_up']=outward_decimal_interval(
                (result['upper'],result['upper']),places=35)[1]
    elif data['kind']=='sdp_dual':
        result=verify_sdp_dual(**data['problem_and_dual'])
    else:
        raise ValueError('unknown kind; use fixed_polynomial or sdp_dual')
    print(json.dumps(jsonable(result),ensure_ascii=False,indent=2))


if __name__=='__main__': main()
