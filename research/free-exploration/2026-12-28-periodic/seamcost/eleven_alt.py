"""Explicit boxes and entropy extrema. Only the final stretch ratio may vary."""

from entropy import Q, axis


if __name__ == "__main__":
    limit = Q(1, 110)
    for prefix in [(3, 4, 7), (3, 4, 6, 7), (3, 4, 5, 7), (3, 4, 5, 6, 7)]:
        print("at least", prefix)
        axis(prefix, False, limit)
    print("PASS independent s/x <", limit)
