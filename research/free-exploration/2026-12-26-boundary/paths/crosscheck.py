"""Independent diagnostics using character sums, Jacobi quadrature and site incidence."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import argparse
import math
import subprocess
import mpmath as mp
import numpy as np
from scipy.special import eval_jacobi, roots_jacobi
from shape import box, check


def pair(r, tau, d):
    # Geometric Jacobi quadrature rather than the Chebyshev/resolvent recurrence.
    def states(sign):
        alpha, beta = 0.5, 0.5
        if sign < 0:
            alpha += 1
        if sign > 0:
            beta += 1
        x, w = roots_jacobi(d+3,alpha,beta)
        w /= w.sum()
        n = np.arange(d)
        def basis(y):
            return eval_jacobi(n[None,:],alpha,beta,y[:,None])
        p = basis(x)
        lengths = np.sqrt(w@(p*p))
        q = p/lengths
        kinetic = 0.75*abs(sign)+n*(n+2+abs(sign))/2
        H = np.diag(kinetic)-r*(q.T@(q*(w*x)[:,None]))
        values, coeff = np.linalg.eigh(H)
        return values, x, w, lambda y: (basis(y)/lengths)@coeff

    e, x, w, ground = states(0)
    eq = (w*x)@(ground(x)[:,0]**2)
    cont, grid, lag = [], [], []
    for sign in (1,-1):
        energy, y, u, vectors = states(sign)
        z = energy-e[0]
        weights = ((u*ground(y)[:,0])@vectors(y))**2
        check(abs(sum(weights)-(1+sign*eq))<1e-10 and np.min(z)>0,'vector sum')
        cont.append(weights@(1/z))
        grid.append(weights@(1/np.tanh(tau*z/2)))
        lag.append(weights@np.exp(-tau*z))
    def corr(v):
        return (v[0]-v[1])/(v[0]+v[1])
    return np.array([eq,corr(cont),corr(grid),sum(lag)/2])


def spectral_heat(t, x):
    # t >= .05, terms beyond n=300 suppressed even after the cancellation at pi.
    m = mp.mpf(x)
    t = mp.mpf(t)
    a = mp.sin(m)
    return mp.log(mp.fsum(n*(mp.sin(n*m)/a if x else n)*mp.exp(-t*(n*n-1)/4)
                          for n in range(1,301)))


def heat_test(binary):
    samples = list(product([0.05,0.15,0.3,0.5,0.8,1.0],
                           [0.,1e-9,1e-7,1e-4,.1,1.,2.,math.pi-1e-3,math.pi-9e-6,math.pi-1e-9,math.pi]))
    payload = ''.join(f'{t} {x}\n' for t,x in samples)
    observed = subprocess.check_output([str(binary.resolve()), 'heat'], text=True, input=payload)
    lines = observed.splitlines()
    check(len(lines)==len(samples),'heat count')
    with mp.workdps(190):
        worst = max(float(abs(mp.mpf(z)-spectral_heat(t,x))) for z,(t,x) in zip(lines,samples))
    print('heat log',len(samples),'tests, worst absolute discrepancy',f'{worst:.2g}')
    check(worst<1e-9,'heat images')


def geometry(width, bc):
    """Generate incidences by expanding each vertex into 12 squares.

    Compare the matrices of *all* active signed edge words (allow cyclic
    moves) plus the central face coefficient. Verify the reflection, too.
    """
    n,fs,labels,modes = box(width,bc)
    eye = np.eye(3,dtype=int)
    squares = set()
    V = set(product(range(5),range(width),range(width)))
    star = set()
    for t in V:
        a = np.array(t)
        for i in range(3):
            star.add((t,i))
            star.add((tuple(a-eye[i]),i))
        for i,j in combinations(range(3),2):
            for p,q in product((0,1),repeat=2):
                squares.add((tuple(a-p*eye[i]-q*eye[j]),i,j))
    ids = {k:i+1 for i,k in enumerate(sorted(star))}
    check(n==len(ids),'link count')
    words = []
    for start,i,j in squares:
        t = np.array(start)
        seq = []
        c = 1
        for k, s in [(i,1),(j,1),(i,-1),(j,-1)]:
            v = t if s>0 else t-eye[k]
            if (tuple(v),k) in ids:
                seq.append(s*ids[tuple(v),k])
            elif bc=='flux':
                c *= (-1)**int(sum(v[:k])%2)
            t = t+s*eye[k]
        words.append((c,seq))
    def cyclic(word):
        return min(tuple(q[i:]+q[:i]) for q in [word,[-t for t in word[::-1]]]
                   for i in range(len(word)))
    target = Counter((c,cyclic(w)) for c,w in fs)
    check(Counter((c,cyclic(w)) for c,w in words)==target,'words')
    reverse = {}
    for (t,k),idx in ids.items():
        new = (4-t[0]-int(k==0),*t[1:])
        reverse[idx] = ids[new,k]*(-1 if k==0 else 1)
    check(Counter((c,cyclic([reverse[abs(j)]*(1 if j>0 else -1) for j in w]))
                  for c,w in fs)==target,'reflection')
    print(bc, width, n, 'links', len(fs),'faces', 'lengths',sorted(Counter(len(w) for c,w in fs).items()),
          'reflection OK',len(labels),'layers-faces',len(modes),'layer-links')


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('binary',type=Path)
    args = parser.parse_args()
    for r,h in [(0,.5),(1,.5),(1,.25)]:
        v = pair(r,h,32)
        check(np.abs(v-pair(r,h,16)).max()<1e-10, 'cutoff check')
        print('r',r,'h',h,'zero-temperature same, continuous, grid, lag',
              *[f'{x:.11f}' for x in v])
    for width in [3,4]:
        for bc in ['flat','flux']:
            geometry(width,bc)
    heat_test(args.binary)
