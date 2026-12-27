"""Exact binary layers and constrained columns for PRODUCT.md. Only stdlib."""
from fractions import Fraction as F
from itertools import product
from math import prod

PM = (-1, 1)


def require(condition):
    if not condition:
        raise ArithmeticError('failed exact table check')


def exp_minus(x, n=21):
    """Odd and even Taylor sums enclose exp(-x) for all x >= 0."""
    require(x >= 0 and n % 2 == 1)
    term = total = F(1)
    for k in range(1, n + 1):
        term *= -F(x, k)
        total += term
    return total, total - term * F(x, n + 1)


def law(r):
    return {(a, b): (1 + a*b*r)/4 for a, b in product(PM, repeat=2)}


def kernel(pi, key):
    # Keep key(x) fixed, heat-bath resample the rest.
    den = {key(x): sum(p for y, p in pi.items() if key(y) == key(x)) for x in pi}
    return {(x, y): p/den[key(x)] if key(x) == key(y) else F(0)
            for x in pi for y, p in pi.items()}


def act(k, f):
    return {x: sum(k[x, y]*f[y] for y in f) for x in f}


def layer(r):
    pi = law(r)
    ks = [kernel(pi, lambda x: x[j]) for j in range(2)]
    modes = []
    for s in PM:
        v = {x: F(x[0]+s*x[1], 2) for x in pi}
        p = sum(pi[x]*v[x]**2 for x in pi)
        lam = 1-s*r
        w = [act(k, v) for k in ks]
        require(all(2*v[x]-w[0][x]-w[1][x] == lam*v[x] for x in pi))
        modes.append((p, lam))
    # Each normalized odd mode has disjoint support from the other.
    # Pointwise vector norms <= 1 give the dual diagonal bound on each.
    G = 1-sum(p*max(0, 1-lam) for p, lam in modes)
    lo, hi = [sum(p*exp_minus(lam)[k] for p, lam in modes) for k in range(2)]
    require(G/2 <= 1-hi <= 1-lo <= G)
    print("correlation", r, "static", G, "modes", *(f"{p}@{lam}" for p, lam in modes))
    return modes, lo, hi


def odd_product():
    layers = [layer(r) for r in (F(0), F(1, 3), F(4, 5))]
    # Quotient by one sign reversal per layer.  The eight relative
    # sign patterns support disjoint eigenvectors of the odd restriction.
    data = [(prod(p for p, _ in choices), sum(l for _, l in choices))
            for choices in product(*(u[0] for u in layers))]
    require(sum(p for p, _ in data) == 1)
    # Independent comparison on all 64 states: build all 256 odd tables.
    points = list(product(product(PM, repeat=2), repeat=len(layers)))
    basis = [tuple(prod(F(a+s*b, 2) for (a, b), s in zip(x, z))
                   for z in product(PM, repeat=len(layers))) for x in points]
    for signs in product(PM, repeat=len(data)):
        vals = [sum(a*b for a, b in zip(row, signs)) for row in basis]
        require(all(abs(x) == 1 for x in vals))
        # Extract coefficients by reading the representative of each orbit.
        coeffs = tuple(vals[points.index(tuple((1, s) for s in z))]
                       for z in product(PM, repeat=len(layers)))
        require(coeffs == signs)
    # All coefficients saturate the diagonal upper bound. Integrate each
    # exponential with the unit exponential density, without quadrature.
    B = 1-sum(p/(1+lam) for p, lam in data)
    Clo, Chi = (1-prod(u[i] for u in layers) for i in (2, 1))
    require((1-exp_minus(1)[0])*Chi <= B <= Clo)
    require(Chi**2 <= 2*Clo)  # R=C in this example
    print("odd signs", 2**len(data), "resolvent loss", B,
          "unit-time loss bracket / 1e9", int(Clo*10**9), 1+int(Chi*10**9))


def slab(pair):
    # Three rows, two columns, both column products fixed.
    r = (F(2, 3), F(1, 4), F(3, 5))
    full = list(product(PM, repeat=3))
    def quotient(x):
        return tuple(a*b for a, b in zip(*x))
    w = {x: prod(law(z)[row] for z, row in zip(r, zip(*x)))
         for x in product(full, repeat=2) if tuple(map(prod, x)) == pair}
    pi = {x: p/sum(w.values()) for x, p in w.items()}
    H = kernel(pi, quotient)
    P = kernel(pi, lambda x: 0)
    ks = [kernel(pi, lambda x: x[j]) for j in range(2)]
    # Test matrix identities on every coordinate vector. H enforces the
    # simultaneous even row flips. A H = 2(H-P) on this two-column table.
    for i in pi:
        u = {x: F(i == x) for x in pi}
        v = act(H, u)
        p = act(P, u)
        require(act(H, v) == v and act(P, v) == p and act(H, p) == p)
        imgs = [act(k, v) for k in ks]
        require(all(act(H, act(k, u)) == z for k, z in zip(ks, imgs)))
        require(all(2*v[x]-sum(z[x] for z in imgs) == 2*(v[x]-p[x]) for x in pi))
    return len(pi)


def columns():
    print("column products", *(slab(p) for p in product(PM, repeat=2)))
    # On two independent H-invariant slabs check the tensor inequality
    # on all four joint spectral subspaces, t=1/8.
    t = F(1, 8)
    for pc in product((0, 1), repeat=2):
        eigenvalue = 2*(2-sum(pc))
        upper = 1-prod(1-v for v in pc)*exp_minus(t*eigenvalue)[0]
        require(upper <= t*eigenvalue+sum(pc))
    print("slab identities and tensor inequality passed")


if __name__ == "__main__":
    odd_product()
    columns()
