"""Floating exploration for clustered polar factors. Never certifies rows."""

from local import info, shrink
import numpy as np
from functools import cache
from itertools import groupby


@cache
def ident(code):
    v, a, d, key = info(code)
    return (v, d, key) if d > 1 else None


def pieces(cap, raw="pc.txt", only=None):
    with open(raw, "rb") as f:
        for i, rows in groupby(
            (list(map(int, row.split())) for row in f), key=lambda a: a[0]
        ):
            if only is not None and i not in only:
                continue
            sites = {}
            out = []
            for _, j, w, *codes in rows:
                sel = []
                for code in codes:
                    t = ident(code)
                    if t:
                        x, d, k = t
                        sites[x] = d
                        sel.append((x, k))
                if sel:
                    out.append((j, w, sel))
            # sort first by local dimension, then by vertex number
            groups = []
            dims = []
            for x in sorted(sites, key=lambda x: (sites[x], x)):
                d = sites[x]
                if not dims or dims[-1] * d > cap:
                    dims.append(1)
                    groups.append([])
                dims[-1] *= d
                groups[-1].append(x)
            ids = {x: r for r, g in enumerate(groups) for x in g}
            buckets = [[] for g in groups]
            for j, w, sel in out:
                num = {ids[x] for x, k in sel}
                e = dict(sel)
                for r in num:
                    key = tuple(e.get(x, -sites[x]) for x in groups[r])
                    buckets[r].append((j, w, len(num), key))
            for d, items in zip(dims, buckets):
                yield i, d, items


@cache
def unity(n):
    return np.eye(n)


@cache
def point(key):
    if len(key) == 1:
        return shrink(key[0]) if key[0] > 0 else unity(-key[0])
    return np.kron(point(key[:-1]), point(key[-1:]))
