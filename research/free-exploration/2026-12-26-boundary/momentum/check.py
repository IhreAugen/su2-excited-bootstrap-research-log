"""Finite algebra, torus and matrix checks. Standard library unless --numerical."""
import argparse
import itertools as it
import math
import random
from collections import defaultdict


def require(test, tag):
    if not test:
        raise ArithmeticError(tag)


def local_data(n, y):
    return [sum(1 << j for j in items)
            for m in range(len(y) + 1)
            for items in it.combinations(y, m)]


def cancellation(n, seed):
    """Test local vacuum removal in all columns of an independent bit basis.

    On each cyclic interval generate a general real symmetric operator. Cancel
    its global vacuum column by changing the last available contribution for
    each occupied set. This need not cancel on nonvacuum columns.
    """
    rng = random.Random(seed)
    size = 1 << n
    regions = [sorted({(i+j) % n for j in range(k)})
               for k in (2, 3, 4) for i in range(n)]
    blocks = []
    for y in regions:
        bits = local_data(n, y)
        B = {}
        for a, b in it.combinations_with_replacement(bits, 2):
            B[a, b] = B[b, a] = rng.randint(-8, 8)
        blocks.append((sum(1 << j for j in y), bits, B))
    for a in sorted({a for _, bits, _ in blocks for a in bits if a}):
        terms = [B for _, bits, B in blocks if (a, 0) in B]
        terms[-1][a, 0] = terms[-1][0, a] = -sum(B[a, 0] for B in terms[:-1])

    def dist(i, j):
        return min((i-j) % n, (j-i) % n)

    def label(a):
        occupied = [i for i in range(n) if a >> i & 1]
        u = min(occupied)
        j = max(dist(u, i) for i in occupied)
        return u, j

    groups = defaultdict(lambda: defaultdict(int))
    original, local = [defaultdict(int) for _ in range(2)]
    tested = 0
    for y, bits, B in blocks:
        for x in range(size):
            # Direct embedding of each matrix on its interval.
            for d in bits:
                original[x ^ (x & y) ^ d, x] += B[d, x & y]
            original[x, x] -= B[0, 0]
            if x & y:
                for d in bits[1:]:
                    local[x ^ (x & y) ^ d, x] += B[d, x & y]
                local[x, x] -= B[0, 0]
        for a in bits[1:]:
            u, j = label(a)
            z = sum(1 << i for i in range(n) if dist(i, u) <= j)
            groups[u, j][a] += B[a, 0]
            for x in range(size):
                # Corrected creation and adjoint on the union support.
                c = (int(x & y == 0) - int(x & z == 0)) * B[a, 0]
                if c:
                    require(x & (y | z) and not (x & a), 'local kernel')
                    local[x | a, x] += c
                    local[x, x | a] += c
                    tested += 1
    require(all(not any(v.values()) for v in groups.values()), 'common label')
    require(all(original[x, 0] == local[0, x] == 0 for x in range(size)), 'vacuum')
    require(all(original[i, j] == local[i, j] for i in range(size)
                for j in range(size)), 'cancellation matrix')
    return len(groups), size**2, tested


def gram():
    # Gaussian integer arithmetic, all intermediates below binary64 integer limit.
    values = (-1, 0, 1, 1j, 1-1j, -1+2j)
    total = 0
    for a, b, c, d in it.product(values, repeat=4):
        v, w = (a, b), (c, d)
        norm = sum((x*x.conjugate()).real for x in v)
        speed = sum((x*x.conjugate()).real for x in w)
        z = sum(x.conjugate()*y for x, y in zip(v, w))
        direct = 0
        for i, j in it.product(range(2), repeat=2):
            r = w[i]*v[j].conjugate() + v[i]*w[j].conjugate()
            direct += (r*r.conjugate()).real
        require(direct == 2*norm*speed + 2*(z*z).real, 'outer product')
        require(direct <= 2*norm*speed + 2*z.real**2, 'complex bound')
        total += 1
    return total


def kernel():
    # Column of positive amplitudes and a complex excitation, rectangular
    # Cartesian enumeration. The kernel may have both signs.
    rng = random.Random(609737)
    sides = 0
    for n in range(2, 31):
        phi = [rng.randint(1, 9) for _ in range(n)]
        f = [complex(rng.randint(-6, 6), rng.randint(-7, 7)) for _ in range(n)]
        B = {}
        for i, j in it.combinations_with_replacement(range(n), 2):
            B[i, j] = B[j, i] = rng.randint(-40, 40)
        lhs = rhs = 0
        for i, j in it.product(range(n), repeat=2):
            a = phi[i]*phi[j]*B[i, j]
            lhs += a * f[i].conjugate() * (f[j]-f[i])
            rhs -= a * (f[i]-f[j]).conjugate() * (f[i]-f[j])
        require(2*lhs == rhs, 'real symmetric kernel')
        sides += n*n
    return sides


def axial():
    checked = 0
    small_collisions = []
    for L in range(6, 129):
        for J in range(1, 19):
            exceptions = set()
            for k in range(L):
                images = [2*j*k % L for j in range(1, J+1)]
                if 0 in images:
                    exceptions.add(k)
                else:
                    require(any((J+1)*min(x, L-x) <= L for x in images),
                            'pigeonhole')
                checked += 1
            require(len(exceptions) <= sum(math.gcd(2*j, L)
                                             for j in range(1, J+1)), 'order')
            if J == 1:
                require(len(exceptions) == (1 if L % 2 else 2), 'corners')
        # test the no swap assertion for a pair of parallel strips
        d = L//3
        Y = set(range(L//8+1))
        U = {(x+d) % L for x in Y}
        require(not Y & U, 'separated')
        for h in range(L):
            V = {(x+h) % L for x in Y}
            W = {(x+h) % L for x in U}
            require(not (Y & W and U & V), 'swapped')
            if Y & V and (Y & W or U & V):
                small_collisions.append((L, d, h))
                require(L//3 <= 2*(L//8), 'mixed despite strict separation')
    print('strip overlaps without strict separation (L,d,shift)', small_collisions)
    return checked


def numerical():
    import numpy as np
    rng = np.random.default_rng(590317)
    worst, trace_ratio, total = 0, 0, 0
    for n, h in [(8, 1), (15, 3), (21, 7), (53, 48), (10, 10)]:
        count = 32
        X = rng.normal(size=(n, h*count)) + 1j*rng.normal(size=(n, h*count))
        W = np.linalg.qr(X.T)[0].T * math.sqrt(count)
        data = W.reshape(n, count, h).transpose(1, 0, 2)
        roots, proj = [], []
        for f in data:
            u, s, _ = np.linalg.svd(f, full_matrices=False)
            roots.append((u*s) @ u.conj().T)
            proj.append(u @ u.conj().T)
            require(np.linalg.norm(roots[-1] @ roots[-1]-f@f.conj().T) < 1e-10,
                    'root')
        S = np.mean(roots, axis=0)
        P = np.mean(proj, axis=0)
        require(np.linalg.eigvalsh(P-S@S)[0] > -1e-11, 'trace projection')
        trace_ratio = max(trace_ratio, np.trace(S@S).real/h)
        for i, j in it.combinations(range(count), 2):
            ratio = np.linalg.norm(roots[i]-roots[j])**2/np.linalg.norm(data[i]-data[j])**2
            worst = max(worst, ratio)
            require(ratio <= 2.0000000001, 'absolute-value contraction')
            total += 1
    print('SVD differences', total, 'max squared ratio %.8f' % worst,
          'max mean-root trace/h %.8f' % trace_ratio)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--numerical', action='store_true')
    args = ap.parse_args()
    print('complex gradient quadruples', gram(), 'quadratic kernel entries', kernel())
    print('axis/corner cases', axial(), 'strip periods 6..128')
    for n in range(5, 10):
        print('ring', n, 'labels, full entries, local corrections', *cancellation(n, 1200+n))
    if args.numerical:
        numerical()


if __name__ == '__main__':
    main()
