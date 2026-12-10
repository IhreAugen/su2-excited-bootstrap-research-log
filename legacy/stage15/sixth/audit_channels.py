"""Cross-check the cheaper Rayleigh and contour-resolvent sixth-order reruns."""
import json
from pathlib import Path
from fractions import Fraction as F
HERE=Path(__file__).resolve().parent
def require(v,why):
    if not v:raise ValueError(why)
a=json.loads((HERE/'sixth_channels.json').read_text());b=json.loads((HERE/'channels_verified.json').read_text())
for g in ('absolute_one_face','absolute_dimer'):
    for j in ['2','4','6']:
        x=a[g][j];y=b[g][j]
        require(x['vac']==y['vac'],'ground')
        require(x['scalar_sum']==y['scalar_sum'],'row sum')
        for row in x['shell']:require(sum(map(F,row))==F(y['symmetric_excited']),'symmetric energy')
require(a['one_plus_dimer_contribution']==b['one_plus_dimer_contribution'],'Möbius weights')
require(a['full_sixth_coefficient'] is b['full_sixth_coefficient'] is None,'incomplete full coefficient')
print('Passed two formulas, three orders, all one- and two-face scalar components.')
