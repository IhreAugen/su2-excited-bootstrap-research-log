"""Two stronger high/high symmetric-support budget rows, regular and sharper first return."""
import argparse
from fractions import Fraction as F
from pathlib import Path
import json
from return_certificate import certify
from audit_return import audit
def need(ok,label):
    if not ok:raise ValueError(label)
def graph_constants():
    # n,m>=6 n=m=6 overlap>=4; else n+m>=13, n<=2h via overlap bound and m>=6.
    need(F(6,4)==F(3,2) and 2**2<F(3,2)**2*2,'six vs higher dims')
    # n=4: its four high spin edges occur in tau. m=4: n<=8, h=4; if n>=7 pay dimension.
    need(2**2*64**2 <= F(3,2)**2*128*81,'single high plaquette')
    need(8*F(8,27)*F(3,2)/64==F(1,18) and F(1,18)*F(3,2)==F(1,12),'root constant')
    # The independent first-return projection: sqrt3/4 divided by sqrt192 is 1/32.
    need(F(1,4)/8==F(1,32) and F(3,16)/192==F(1,32)**2 and F(1,2)/16==F(1,32),'distinct')
    need(4*2*F(1,32)==F(1,4) and 4*F(1,2)/9<=F(1,4) and F(1,4)/16==F(1,64),'diagonal')
def main():
    p=argparse.ArgumentParser();p.add_argument('--first',choices=[32,64],type=int,required=True);p.add_argument('--r',type=F);p.add_argument('--anchor-denominator',choices=(1800,2500),type=int,default=2500);a=p.parse_args()
    graph_constants()
    star=F(1,a.anchor_denominator)
    row=certify(r=star if a.r is None else a.r,star=star,a=F(1,12),b=F(1,a.first),momentum_cap=star)
    if star>F(1,2500):row['momentum_cap']=str(star)
    row['return_norm_first']=str(F(1,a.first))
    audit(row)
    print(json.dumps(row,default=str,indent=2))
if __name__=='__main__':main()
