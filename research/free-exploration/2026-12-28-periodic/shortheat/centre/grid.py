"""Locate the first passing 0.001 mesh point for the selected upper bound."""

from paritysum import ctx, F, need, HERE, Z, read, comparison
from math import ceil

ctx.prec = 384
for folder in (Z / "patch16", HERE):
    entry = read(folder / "ledger.txt")
    for flag in (False, True):
        goal = F(".003" if flag else ".020")
        for split in (False, True):

            def all_three(t):
                return [comparison(j, flag, F(t, 1000), entry, split) for j in range(3)]

            lo, hi = 16000, 25000
            while hi - lo > 1:
                k = (lo + hi) // 2
                if max(y[0] for y in all_three(k)) < goal:
                    hi = k
                else:
                    lo = k
            last = max(y[3] for y in all_three(lo))
            values = [y[0] for y in all_three(hi)]
            need(last > goal > max(values), "endpoints")
            print(
                entry[0],
                int(flag),
                int(split),
                "grid",
                hi,
                "x1e9 prev lower",
                last * 10**9 // 1,
                "uppers",
                *(ceil(y * 10**9) for y in values),
            )
