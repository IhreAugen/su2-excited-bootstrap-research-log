"""Check the tilted upper bounds via Arb and direct area elimination."""

from argparse import ArgumentParser
from flint import arb
from ring import HERE, generate, data, tail, check
from surface import spectrum


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--regenerate", action="store_true")
    args = parser.parse_args()
    counts = spectrum()
    for u, time, rate, cap in [
        (5, "1.82", "1.06", 32000),
        (6, "1.85", "1.06", 17000),
        (10, "2", "1.06", 2464),
        (18, "2.4", "1.06", 639),
        (50, "2.55", "1.023", 103),
    ]:
        t = arb(time)
        lam = arb(rate)
        z = u - lam * (u - t)
        cost = arb("4.469") * lam**2 - arb(1) / 400 if u == 50 else 54 * arb("0.09459")
        text = (HERE / "tilted" / f"{u}.txt").read_text()
        if args.regenerate:
            check(generate(t, z) == text, "sector table", u)
        a, b = data(text)
        err = tail(t)
        C = (a.root(3) + err).root(4)
        S = (b.root(3) + err).root(4)
        F = sum(k * C ** (54 - m) * S**m for m, k in counts.items())
        log_cap = F.log() + cost * (u - t) - arb("4.47") * u
        check(log_cap < arb(cap).log(), "trace", u)
        print(
            "T", u, "z", z.str(8), "tail", err.str(12), "upper", log_cap.exp().str(14)
        )
    for n, goal in [(182, "0.02"), (212, "0.003")]:
        r = arb("0.0635")
        first = (arb(639) / arb(goal)).log() / r + 18
        check(n - 1 < first < n, "threshold")
        print("gap continuation crossing", first.str(12))
    check(639 * (-32 * r).exp() < 84, "late control")
    print("PASS five tilted estimates and gap continuation")


if __name__ == "__main__":
    main()
