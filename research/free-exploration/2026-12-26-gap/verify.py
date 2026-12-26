"""Replay from this directory with python3 -O -B -S verify.py [--full]."""
import argparse
import csv
from fractions import Fraction as Q
from io import StringIO
import math
from pathlib import Path
from collections import Counter
from itertools import product, combinations
from pair import certify, N, SCALE, require

HERE = Path(__file__).resolve().parent
CEILING = [Q(0), Q(4, 3), Q(161, 117), Q('2.609'), Q('5.835'),
           Q('14.186'), Q('36.46')]


def control():
    for r, b in [('0.2', '0.370'), ('0.21', '0.406'), ('0.22', '0.460'),
                 ('2/9', '0.491'), ('0.223', None), ('1/4', None)]:
        r = Q(r)
        a = [u*r**i for i, u in enumerate(CEILING)]
        s = sum(a)
        C = s-sum(x*y for i, x in enumerate(a) for j, y in enumerate(a) if i+j <= 6)
        rem = sum(x*y for i, x in enumerate(a) for j, y in enumerate(a) if i+j > 6)
        require(C == s*(1-s)+rem, 'majorant identity')
        if b is None:
            require(C > Q(1, 4), 'expected failed scalar certificate')
            print('FAIL (expected): degree-six budget', r, 'C=', C, '> 1/4')
            continue
        b = Q(b)
        require(s < b < Q(1, 2) and rem < (b-s)*(1-b-s), 'drift budget')
        print('uniform r<=', r, 'b=', b, 'gap>=', 3*(1-2*b),
              'partial=', s, 'margin=', b*(1-b)-C)


def check_ledger(full):
    from clusters import ledger
    raw = (HERE/'clusters.txt').read_text()
    totals = [Q()]*7
    roots = Counter()
    lines = raw.splitlines()[1:]
    for line in lines:
        k, multiplicity, face, digits, blocks, cost = line.split('|')
        k = int(k)
        degree = sum(map(int, digits))
        require(k == len(digits) and Q(cost) >= 0 and int(blocks) >= 0, 'cluster')
        totals[degree] += Q(cost)*int(multiplicity)/k
        if k == degree and face != 'periodic-belt':
            roots[k] += int(multiplicity)
    require(totals[:3] == CEILING[:3], 'one and two faces')
    for n, total in enumerate(totals[1:], 1):
        require(total <= CEILING[n], 'budget exceeded')
        print('order', n, 'rooted sets', roots[n], 'cost', total, '<=', CEILING[n])
    nmax = 6 if full else 4
    values, computed = ledger(nmax)
    selected = [s for s in lines if sum(map(int, s.split('|')[3])) <= nmax]
    require(computed.splitlines()[1:] == selected and values == totals[:nmax+1],
            'regenerated clusters')
    print('regenerated coefficients through', nmax, 'using', len(selected), 'records')
    return roots


def torus_counts(L):
    """Distinct anchored sets of faces on the actual torus. No spatial quotient."""
    incidence = {}
    for a, x in enumerate(product(range(L), repeat=3)):
        for b, (i, j) in enumerate(combinations(range(3), 2)):
            p = 3*a+b
            for first, second in [(i, j), (j, i)]:
                for step in [0, 1]:
                    y = list(x)
                    y[second] = (y[second]+step) % L
                    incidence.setdefault((tuple(y), first), []).append(p)
    adj = [0]*(3*L**3)
    for group in incidence.values():
        require(len(group) == 4, 'edge coordination')
        for i in group:
            adj[i] |= sum(1 << p for p in group)
    sets = {1}
    counts = [1]
    for _ in range(5):
        grown = set()
        for bits in sets:
            mask, hood = bits, 0
            while mask:
                hood |= adj[(mask & -mask).bit_length()-1]
                mask &= mask-1
            hood &= ~bits
            while hood:
                grown.add(bits | (hood & -hood))
                hood &= hood-1
        sets = grown
        counts.append(len(sets))
    return counts


def pair_table():
    table = StringIO()
    writer = csv.writer(table, lineterminator='\n')
    writer.writerow(['left', 'right', 'rad0_lower', 'rad1_lower', 'ang1_lower',
                     'trial_upper', 'gap_lower'])
    rows = [certify(Q(i, 2), Q(i+1, 2)) for i in range(200)]
    require(min(row[-1] for row in rows) >= 1, 'compact interval')
    print('pair cover', len(rows), 'N', N, 'scale', SCALE,
          'worst', list(map(str, min(rows, key=lambda row: row[-1]))))
    writer.writerows(rows)
    for r in (0, 1, 4, 16, 64, 100, 400):
        row = certify(Q(r), Q(r))
        require(row[-1] > 0, 'point estimate')
        print('pair point', r, 'gap>=', row[-1])
        writer.writerow(row)
    return table.getvalue()


def analytic():
    x = Q(3, 7)
    y = Q(1, 2)-x
    require(CEILING[2]/CEILING[1]**2 == Q(161, 208), 'two-face normalization')
    require(Q(161, 208)*x*x-y*(1+2*x+y) == Q(45, 10192), 'obstruction')
    limit = Q(3, 4)*(x+Q(3, 32)*x*y+y*y/4)
    require(limit < Q(13, 40), 'drift obstruction')
    print('necessary for q < 1/2: r <', limit, '< 13/40')
    # Root directions in both large-r inequalities. Use pi < 22/7.
    s, w, u = Q(612, 1000), Q(389, 1000), Q(4243, 1000)
    require(s*s < Q(3, 8) and 2*w*w*Q(22, 7)**2 < 3 and u*u > 18, 'radicals')
    radial = 3*s+7*w-u
    angular = 10*s-u
    require(min(radial*10-Q(39, 16), angular*10-Q(39, 8)) > Q(1, 4), 'weak')
    print('pair r>=100: slopes >=', radial, angular, 'times sqrt(r) before offsets')
    x = Q(4, 5)
    upper = sum(x**k/math.factorial(k) for k in range(6))+x**6/720/(1-x/7)
    require(upper < Q(9, 4), 'exp(4/5)')
    gamma, a = Q(1, 4), Q(1, 10)
    u = 20*Q(1, 9600)
    require(4*u/gamma*(1+2*a)*upper < a and gamma-8*u*upper > Q(17, 80),
            'tile stability')
    print('mixed: u<=', u, 'gap>=', Q(17, 80))
    # Harnack t = 1/sqrt(r), s=t/8.  log(2)<0.7, pi^2<10.
    require(sum(Q(7, 10)**k/math.factorial(k) for k in range(5)) > 2, 'log2')
    require(2+Q(8, 7)*(Q(10, 3)-Q(1, 2)) < Q(21, 4), 'heat exponent')
    for L in (6, 8):
        for z in (1, 2, 8, 20):
            X = 3*L**3*(Q(21, 4)*z+Q(63, 20))
            print('finite L', L, 'r', z*z, 'gap>=', 2*z, '* exp(-', X, ')')
    # Auxiliary space-time test, unweighted cubes.
    for n in (2, 80, 160):
        c = Q(n-1, n)
        loss = 39-(1+6*c+6*c*c)*(1+2*c)
        print('patch', n, 'required gap >', loss)
        if n == 160:
            require(loss < Q(1, 2), 'patch threshold')
            # Crude oscillation bound at t=64 using heat-kernel character tail.
            # (j+1)^2 <= 4^j for j=twice spin, exp(48)>2^64.
            tail = Q(4, 2**64-4)
            r = Q(1, 10**13)
            osc = 3*(n+1)**4*(4*tail+128*r)
            require(tail < Q(1, 2) and 1-osc > loss, 'tiny-r patch check')
            print('patch sufficient at tau=64, r=10^-13, gap >=', 1-osc)
            require(3*(n+1)**4*128 > 2 and loss > Q(1, 3), 'weak negative control')
            print('FAIL (expected): crude patch test at tau=64, r=1')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--full', action='store_true')
    args = ap.parse_args()
    roots = check_ledger(args.full)
    for L in (6, 7):
        counts = torus_counts(L)
        require(counts == [roots[k]-10*int(k == L) for k in range(1, 7)],
                'torus wrap correction')
        print('direct torus counts', L, counts)
    control()
    data = pair_table()
    require(data == (HERE/'pair.csv').read_text(), 'pair ledger')
    analytic()
    print('finite checks passed; see proofs for analytic steps')


if __name__ == '__main__':
    main()
