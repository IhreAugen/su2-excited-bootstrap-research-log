"""Repeat the two thermal comparisons, changing only the stated input."""

import sys
from pathlib import Path
from proof import arguments, Q, times


def test(path):
    T, u, s, x, gamma, g = arguments(path)
    print("control T u full plus early late double (ceil x1e12 traces, floor x1e12 margins)")

    def row(mode, T, u):
        a = times(path, T, u, s, x, gamma, control=mode)
        print(
            mode,
            T,
            u,
            *[-(-v * 10**12 // 1) for v in a[:2]],
            *[v * 10**12 // 1 for v in a[2:]],
            flush=True,
        )

    for mode in ("new", "all-flux", "fixed", "old-moment", "plain-tail", "unlifted"):
        row(mode, T, u)
    if path.stem == "715":
        row("new", Q("10.18"), Q("9.93"))


if __name__ == "__main__":
    for name in sys.argv[1:]:
        test(Path(name))
