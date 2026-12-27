"""A small exact test of the projection in WINDOW, independent of the SU(2) proof."""
from fractions import Fraction as F
from itertools import product

states = range(4)
words = list(product((-1, 1), repeat=3))


def s(x):
    return 1-2*(x & 1)


def t(x):
    return 1-2*(x >> 1)


def kernel(x, y, n):
    # Two independent reversible binary chains with different eigenvalues.
    return (1+F(999, 1000)**n*s(x)*s(y))*(1+F(1, 2)**n*t(x)*t(y))/4


def enumerate_word(word, channel, strength):
    result = [[F(0)]*4 for _ in states]
    for path in product(states, repeat=5):
        w = F(1, 4)
        for a, b in zip(path, path[1:]):
            w *= kernel(a, b, 1)
        for bit, x in zip(word, path[1:-1]):
            w *= (1+strength*bit*channel(x))/2
        result[path[0]][path[-1]] += w
    return result


def audit(channel, strength):
    gamma_sq = F(0)
    mass = F(0)
    h = [F(0)]*4
    norm = F(0)
    for word in words:
        endpoints = enumerate_word(word, channel, strength)
        left = [sum(row) for row in endpoints]
        right = list(map(sum, zip(*endpoints)))
        p = sum(left)
        mass += p
        # HS upper bound from the full conditional joint table.
        chi = sum(endpoints[i][j]**2/(left[i]*right[j]) for i, j in product(states, repeat=2))-1
        gamma_sq = max(gamma_sq, chi)
        pred = sum(left[i]*s(i) for i in states)/p
        norm += p*pred**2
        for j in states:
            h[j] += 4*right[j]*pred
    if mass != 1 or norm > 1 or sum(h) != 0:
        raise ArithmeticError('normalization')
    coeff = sum(u*s(i) for i, u in enumerate(h))/4
    z = F(999, 1000)**4
    if (coeff-z)**2 > gamma_sq:
        raise ArithmeticError('conditional covariance')
    # Reflection directly across an eight-step unobserved gap.
    correlation = sum(h[i]*kernel(i, j, 8)*h[j] for i, j in product(states, repeat=2))/4
    if correlation < z*z*coeff**2:
        raise ArithmeticError('lost Rayleigh component')
    print('channel', channel.__name__, 'strength', strength, 'word count', len(words), 'mass', mass)
    print('conditional HS squared', gamma_sq)
    print('prediction variance', norm, 'projection', coeff)
    print('reflected correlation before normalization', correlation)
    return gamma_sq, norm, coeff


if __name__ == '__main__':
    noisy = audit(s, F(9, 10))
    blind = audit(t, F(9, 10))
    exact = audit(s, F(1))
    # The first experiment failed the proposed 1/100 test in the noisy case.
    print('worst conditional HS squared below 1/100 for noisy reads:', noisy[0] < F(1, 100))
    if blind[0] < F(9, 10) or blind[1:] != (0, 0):
        raise ArithmeticError('blind control')
    if exact[0] != F(1, 2)**8 or exact[2] != F(999, 1000)**4:
        raise ArithmeticError('noiseless control')
