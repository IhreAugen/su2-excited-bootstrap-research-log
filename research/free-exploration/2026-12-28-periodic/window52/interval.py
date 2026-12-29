"""From codimension one to the physical short-box gap, including the shift loss."""

from box_a import targets, SHIFT, Q, need
from spectrum import LOWER, energy, SHAPE, trial, data, bilinear, lower  # noqa: E402


def bounds():
    (_, N, _, _), _ = data()
    v = trial(7, SHAPE)
    norm = bilinear(N, v, v)
    need(LOWER == SHIFT and v[0](0) == 1, "shift")
    a = Q(".95")
    m = lower(a, "gap")
    need(m == Q(".159"), "start")
    # c - delta is the independently certified vacuum coefficient.
    print("R delta min_Bernstein_x1e12 previous_margin_x1e12 compression gap gap_floor_x1e9")
    last = m
    for (b, _, t), delta in zip(targets(), map(Q, ["-.0009", "0", ".0006", ".00065"]), strict=True):
        margin = energy() + delta * norm
        minimum = min(margin.bernstein(b))
        need(minimum > 0, "Rayleigh", b)
        # Derivative at b of the interpolated lower bound after correcting the shift.
        need(
            b > a and (t - m) / (b - a) + SHIFT * (b - a) - 2 * delta * b <= 0 and SHIFT > delta,
            "monotone",
        )
        gap = t - delta * b * b
        need(0 < gap <= last, "nested")
        print(b, delta, minimum * 10**12 // 1, energy()(b) * 10**12 // 1, t, gap, gap * 10**9 // 1)
        a, m, last = b, t, gap


if __name__ == "__main__":
    bounds()
