"""Run independent arithmetic before comparing to the archived calculations."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json
import subprocess
import sys

from geometry import ROOT, classes, closed_surfaces, sides

HERE = Path(__file__).resolve().parent


def need(ok, name):
    if not ok:
        raise RuntimeError(name)


def execute(script, *args):
    return subprocess.check_output([sys.executable, '-E', '-O', '-B', '-S',
                                    script, *args], cwd=HERE)


def no_float(s):
    raise ValueError('inexact JSON number '+s)


def decode(data):
    return json.loads(data, parse_float=no_float, parse_constant=no_float)


def geometry_record():
    rows = []
    for n in range(1, 5):
        groups = list(classes(n))
        sets = [frozenset(C) for _, images in groups for C in images]
        need(len(set(sets)) == len(sets), 'duplicate embedding')
        for C in sets:
            seen = {ROOT}
            for _ in range(n-1):
                seen |= {p for p in C if any(set(sides(p)) & set(sides(q))
                                            for q in seen)}
            need(len(C) == n and seen == set(C), 'disconnected')
        rows.append(dict(faces=n, orbits=len(groups), rooted_sets=len(sets)))
    completed = list(closed_surfaces())
    for C in completed:
        edges = [e for p in C for e in sides(p)]
        need(len(set(C)) == 6 and len(set(edges)) == 12 and
             all(edges.count(e) == 2 for e in edges), 'surface incidence')
    return dict(connected=rows, completions=completed)


def main():
    raw = execute('recheck.py')
    check = decode(raw)
    original = execute('verify.py', '--json')
    rows = decode(original)
    need(check['rows'] == rows, 'independent rows vs original')
    need(raw == (HERE/'check.json').read_bytes(), 'stored rational output')
    need(sha256(original).hexdigest() ==
         'bfa32a92d12f2634a948e6230c2f31d599fb5a8fe2c064373ac0e8f3873c027a',
         'handoff reference JSON')
    print('PASS exact fields:', sum(map(len, rows)), 'across', len(rows), 'cases')
    tick = Q(1, 10**10)
    for entry in rows:
        r, c, lo, hi = (Q(entry[k]) for k in ('r', 'C', 'lo', 'hi'))
        mid = 9-Q(71, 70)*r*r
        need(lo**2 <= mid-c*r**4 < (lo+tick)**2, 'lower endpoint')
        need((hi-tick)**2 < mid+c*r**4 <= hi**2, 'upper endpoint')
        need(Q(entry['count']) < Q('0.983920') and Q(entry['sigma']) > Q('0.1915'),
             'rank/Gram')
        need(Q(check['elimination'][entry['r']]['D0']) > 0, 'block inverse')
    for script, log in [('verify.py', 'results.txt'), ('audit.py', 'audit-results.txt'),
                        ('cluster.py', 'cluster-results.txt')]:
        need(execute(script) == (HERE/log).read_bytes(), 'log '+script)
        print('PASS', script, log)
    need(decode(json.dumps(geometry_record())) == decode((HERE/'geometry.json').read_bytes()),
         'geometry record')
    print('PASS geometry snapshot. No higher-order return evaluated.')
    print('PASS finite checks only. See PROOF.md for the analytic argument.')


if __name__ == '__main__':
    main()
