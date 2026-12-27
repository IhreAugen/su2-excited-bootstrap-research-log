"""Check the Fourier phase on the real axis before integrating any inner events."""

from rational import Q, ONE, trial_form, even
from gaps import reduced, guard
from chambers import chamber


def direct(entries, p, q, w):
    real = imag = Q(0)
    for left, right, terms in entries:
        for rates, v in terms.items():
            a, b = Q(v.numerator, v.denominator * 16), Q(0)
            for k, r in enumerate(rates):
                delta = sum(i > k for i in right) - sum(i > k for i in left)
                s = (
                    r
                    + (12 + 4 * p) * (left[0] <= k < left[1])
                    + (12 + 4 * q) * (right[0] <= k < right[1])
                )
                t = 2 * w * delta
                scale = Q(4, s * s + t * t)
                a, b = scale * (s * a + t * b), scale * (s * b - t * a)
            real += a
            imag += b
    guard(not imag, "odd phase")
    return real


def check(kind):
    raw = list(chamber(kind))
    data = reduced(kind)
    w = 2

    def quadratic(indices):
        pair = ({(n, 0): ONE for n in indices}, ONE)
        n, d = even(trial_form(pair, data))
        return n(w * w) / d(w * w)

    mixed = (quadratic((3, 7)) - quadratic((3,)) - quadratic((7,))) / 2
    a = direct(raw, Q(3, 2), Q(7, 2), w)
    guard(a == mixed, (a, mixed))
    print(kind, "omega", w, "p=3/2 q=7/2", mixed, flush=True)


if __name__ == "__main__":
    for name in ("side", "self"):
        check(name)
