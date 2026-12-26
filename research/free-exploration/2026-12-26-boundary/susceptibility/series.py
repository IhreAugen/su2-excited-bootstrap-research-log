"""Connected, two-source static response on the 5 x 3 x 3 star.

When outdir is supplied, write every contributing multiset and an exact
series table. No numerical correlation data are read.
"""
from collections import defaultdict
from fractions import Fraction as Q
from math import prod
from pathlib import Path
import sys
from surfaces import Section, check
from log_energy import coefficient

SITES = [(0,0,4),(1,1,4),(0,1,6),(0,2,6)]


def normalized(cov,x,y,n):
    """Power series of cov/sqrt(x*y), x[0]==y[0]>0."""
    def mul(a,b):
        return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(n+1)]
    check(x[0]==y[0]>0, 'unperturbed susceptibility')
    square = mul(x,y)
    root = [x[0]]
    for j in range(1,n+1):
        root.append((square[j]-sum(root[i]*root[j-i] for i in range(1,j)))/(2*x[0]))
    check(mul(root,root)==square, 'sqrt product')
    vals = []
    for j in range(n+1):
        vals.append((cov[j]-sum(root[i]*vals[j-i] for i in range(1,j+1)))/root[0])
    check(mul(vals,root)==cov[:n+1], 'normalization')
    return vals


def main(out=None):
    flat = Section(3,'flat')
    flux = Section(3,'flux')
    check(flat.words==flux.words, 'central signs')
    coeffs = defaultdict(lambda:[Q()]*7)
    log = ['a,b,n,faces,flux_sign,Re,Im']
    for a,b,nmax in SITES:
        print('sources',a,b,'orders 0..',nmax,flush=True)
        for n in range(nmax+1):
            terms = list(flat.generate(a,b,n))
            for term in terms:
                sign = prod(flux.sign[p] for p in (flux.probes[a],flux.probes[b])+term)
                vals = [coefficient(flat,a,b,term,v) for v in (False,True)]
                log.append(','.join(map(str,(a,b,n,' '.join(map(str,term)),sign,*vals))))
                for k,value in enumerate(vals):
                    check(isinstance(value,Q),'exact')
                    coeffs['flat',k,a,b][n] += value
                    coeffs['flux',k,a,b][n] += sign*value
            print(n,len(terms),flush=True)
    rows = ['geometry,probe,quantity,n,coefficient,decimal']
    def record(name,values):
        for n,v in enumerate(values):
            rows.append(','.join([bc,word,name,str(n),str(v),f'{float(v):.14g}']))
    for bc in ['flat','flux']:
        for k,word in enumerate(['Re','Im']):
            print(bc,word)
            m = lambda a,b: coeffs[bc,k,a,b]
            for a,b,nmax in SITES:
                record('S'+str(a)+str(b),m(a,b)[:nmax+1])
            for j in (1,2):
                cov = m(0,j)
                # The denominator contributes only through degree 6-2j.
                # Use zero placeholders only beyond that proven cutoff.
                p = normalized(cov,m(0,0),m(1,1) if j==1 else m(0,0),6)
                check(all(x==0 for x in cov[:2*j]), 'separation order')
                record('rho0'+str(j),p)
                print('  rho0'+str(j),*[f'{float(v):.10g}' for v in p])
                print('  r=1 partial sums at orders 2,4,5,6',*[f'{float(sum(p[:i+1])):.10g}' for i in (2,4,5,6)])
    if out is not None:
        out.mkdir(exist_ok=True,parents=True)
        for name,data in [('multisets.csv',log), ('coefficients.csv',rows)]:
            with (out/name).open('x') as stream:
                stream.write('\n'.join(data)+'\n')


if __name__=='__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else None)
