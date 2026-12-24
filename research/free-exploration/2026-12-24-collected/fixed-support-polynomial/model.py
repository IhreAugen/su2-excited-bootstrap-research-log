"""Independent numerical proposal generator for a fixed SU(2) plaquette.

Numerics in this module propose vectors; spectral_cert and moment_cert are the
exact rational verifiers. G = h - r W, h|n> = n(n+2)|n>, W off-diagonal = 1/2.
"""
from fractions import Fraction
import mpmath as mp


def character_polynomials(k):
    """Integer coefficients of U_0(x),...,U_k(x), in increasing powers."""
    polys = [[1]]
    if not k:
        return polys
    polys.append([0, 2])
    for n in range(1, k):
        p = [0] + [2 * a for a in polys[n]]
        for i, a in enumerate(polys[n - 1]):
            p[i] -= a
        polys.append(p)
    return polys


def mp_value(x):
    if isinstance(x, Fraction):
        return mp.mpf(x.numerator) / x.denominator
    return mp.mpf(x)


def apply_w(v):
    """Infinite half-line multiplication; always retain the newly reached site."""
    out = [v[0] * 0] * (len(v) + 1)
    for i, a in enumerate(v):
        if i:
            out[i - 1] += a / 2
        out[i + 1] += a / 2
    return out


def moments_from_vector(v, max_order):
    """Zero extension before powers: never use (P W P)^p at the boundary."""
    norm = sum(a * a for a in v)
    current = list(v)
    out = []
    for j in range(max_order + 1):
        out.append(sum(a * current[i] for i, a in enumerate(v)) / norm)
        current = apply_w(current)
    return out


def mp_spectrum(n=24, r=1):
    h = mp.matrix(n)
    r = mp_value(r)
    for j in range(n):
        h[j, j] = j * (j + 2)
        if j:
            h[j, j - 1] = h[j - 1, j] = -r / 2
    eigenvalues, eigenvectors = mp.eigsy(h)
    v = [eigenvectors[j, 0] for j in range(n)]
    if v[0] < 0:
        v = [-a for a in v]
    return eigenvalues, v


def moment_matrices(moments, degree, basis="character"):
    m = [mp_value(x) for x in moments]
    k = degree
    s = mp.matrix(k)
    d = mp.matrix(k)
    for a in range(k):
        for b in range(k):
            i, j = a + 1, b + 1
            s[a, b] = m[i + j] - m[i] * m[j]
            d[a, b] = i * j * (m[i + j - 2] - m[i + j])
    if basis == "monomial":
        return s, d, mp.eye(k)
    if basis != "character":
        raise ValueError("basis must be character or monomial")
    polys = character_polynomials(k)
    transform = mp.matrix(k)
    for j in range(k):
        for i, a in enumerate(polys[j + 1][1:]):
            transform[i, j] = a
    return transform.T * s * transform, transform.T * d * transform, transform


def ritz(moments, degree, basis="character"):
    s, d, transform = moment_matrices(moments, degree, basis)
    l = mp.cholesky(s)
    invl = l ** -1
    a = invl * d * invl.T
    # Enforce the mathematically exact symmetry against round-off only.
    a = (a + a.T) / 2
    eig, v = mp.eigsy(a)
    coeff = mp.lu_solve(l.T, v[:, 0])
    mono = transform * coeff
    # A fixed normalization makes uncertainty comparisons easy to interpret.
    scale = mono[0]
    if abs(scale) < mp.mpf("1e-40"):
        scale = max(abs(x) for x in mono)
    mono = [mp.mpf(0)] + [x / scale for x in mono]
    seig = mp.eigsy(s, eigvals_only=True)
    return {"value": eig[0], "coefficients": mono,
            "condition": seig[degree-1] / seig[0],
            "smallest_covariance_eigenvalue": seig[0]}


def rational_coefficients(coefficients, digits=50):
    return [Fraction(mp.nstr(c, digits)) for c in coefficients]


def direct_ritz_check(v, r, degree):
    """Independent S and <a_i v,(H-E)v> in the padded character basis.

    This is an approximate-state comparison only. Its difference from the
    ground-state Dirichlet matrix is controlled separately by the residual.
    """
    r = mp_value(r)
    m = moments_from_vector(v, 2 * degree)
    norm = mp.sqrt(sum(x*x for x in v))
    v = [x/norm for x in v]
    size = len(v) + degree + 2
    v = v + [mp.mpf(0)] * (size - len(v))
    def h_apply(a):
        out = [mp.mpf(i*(i+2))*a[i] for i in range(size)]
        for i in range(size-1):
            out[i] -= r*a[i+1]/2
            out[i+1] -= r*a[i]/2
        return out
    h0 = h_apply(v)
    e = sum(x*y for x,y in zip(v,h0))
    states = []
    cur = v
    for i in range(1, degree+1):
        cur = apply_w(cur)[:size]
        states.append([cur[j] - m[i]*v[j] for j in range(size)])
    direct_s = mp.matrix(degree)
    direct_d = mp.matrix(degree)
    for i in range(degree):
        for j in range(degree):
            direct_s[i,j] = sum(x*y for x,y in zip(states[i],states[j]))
            hj = h_apply(states[j])
            direct_d[i,j] = sum(states[i][a]*(hj[a]-e*states[j][a]) for a in range(size))
    s, d, _ = moment_matrices(m, degree, "monomial")
    return {"gram_error": max(abs(x) for x in direct_s-s),
            "dirichlet_error": max(abs(x) for x in direct_d-d)}


def algebra_checks(max_degree=12):
    """Exact independent polynomial checks of h and the double commutator."""
    def add(a,b,scale=1):
        out = [0] * max(len(a),len(b))
        for i,x in enumerate(a): out[i] += x
        for i,x in enumerate(b): out[i] += scale*x
        while len(out)>1 and out[-1]==0: out.pop()
        return out
    def mul(a,b):
        out = [0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b): out[i+j] += x*y
        return out
    def h(a):
        out=[0]*len(a)
        for i,x in enumerate(a):
            out[i] += i*(i+2)*x
            if i>=2: out[i-2] -= i*(i-1)*x
        return out
    def derivative(a): return [i*a[i] for i in range(1,len(a))] or [0]
    for i in range(1,max_degree+1):
        for j in range(1,max_degree+1):
            f,g=[0]*i+[1],[0]*j+[1]
            # [f,[h,g]]1 = f h(g) + g h(f) - h(fg).
            lhs=add(add(mul(f,h(g)),mul(g,h(f))),h(mul(f,g)),-1)
            rhs=mul([2,0,-2],mul(derivative(f),derivative(g)))
            if add(lhs,rhs,-1) != [0]:
                raise ArithmeticError((i,j,"double commutator"))
    for n,p in enumerate(character_polynomials(max_degree)):
        if add(h(p),[n*(n+2)*a for a in p],-1) != [0]:
            raise ArithmeticError((n,"Casimir character eigenfunction"))
    return {"double_commutator_pairs":max_degree**2,
            "character_eigenfunctions":max_degree+1,"status":"PASS"}
