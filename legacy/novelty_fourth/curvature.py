"""Fourth-order isotropic curvature at zero momentum in face-center coordinates."""
from fractions import Fraction as F
from pathlib import Path
from itertools import permutations
from math import prod
from collections import defaultdict
import json

def run():
    d=json.loads(Path(__file__).with_name('symbol.json').read_text())
    one=[(tuple(x),i,j,F(v))for (x,i,j),v in d['one_column']]
    # Center offsets in doubled units. Transform source face xy to all other orientations via permutations.
    shell=defaultdict(F);first=defaultdict(F);second=defaultdict(F)
    for source,perm in enumerate([(0,1,2),(0,2,1),(1,2,0)]):
        a,b=sorted(perm[:2])
        for x,i,j,w in one:
            c,e=sorted([perm[i],perm[j]])
            delta=tuple(2*x[perm.index(h)]+(int(h in(c,e))-int(h in(a,b)))for h in range(3))
            shell[((a,b),(c,e))]+=w
            for m in range(3):
                first[((a,b),(c,e),m)]+=w*F(delta[m],2)
                for n in range(3):
                    second[(m,n)]-=w*F(delta[m]*delta[n],12)
    if any(first.values()):raise ArithmeticError('first derivatives of center-stencil do not vanish')
    if any(second[(m,n)] for m in range(3)for n in range(m)):raise ArithmeticError('off diagonal Hessian')
    h4=second[(0,0)]
    if {second[(m,m)]for m in range(3)}!={h4}:raise ArithmeticError('cubic isotropy failed')
    return dict(fourth_curvature=str(h4),fourth_curvature_decimal=float(h4),
             leading_curvature='2/63',convention='d2 E(k)/d(k_1)^2, radians and unit spatial spacing')
if __name__=='__main__':print(json.dumps(run(),indent=2))
