"""Check oriented links and Cauchy weights by expanding actual periodic stars."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product


def check(ok):
    if not ok:
        raise ArithmeticError("incidence or weighted Cauchy check failed")


def expand(L, axis):
    def shift(v, d):
        return tuple((v[j] + int(j == d)) % L for j in range(3))

    stars = defaultdict(set)
    ends = {}
    faces = []
    for v in product(range(L), repeat=3):
        for d in range(3):
            edge = (v, d)
            ends[edge] = {v, shift(v, d)}
            for u in ends[edge]:
                stars[u].add(edge)
            for b in range(d):
                faces.append({edge, (v, b), (shift(v, d), b), (shift(v, b), d)})
    check(all(len(t) == 6 for t in stars.values()))
    # Anchor the sheet at the periodic wrap. Translation covers the other sheets.
    A = {e for e in ends if e[1] == axis and e[0][axis] == L-1}
    n = L**2
    counts = Counter()
    crossed = 0
    for face in faces:
        if A & face:
            check(len(A & face) == 2)
            counts.update(face)
    check(len(A) == n and Counter(counts.values()) == {4: n, 1: 4*n})
    for e in A:
        planes = Counter(tuple(sorted({i[1] for i in f})) for f in faces if e in f)
        check(sorted(planes.values()) == [2, 2])
        crossed += 4
    check(crossed == 4*n)

    def exit_edges(root):
        other = {}
        for v in root:
            incoming = stars[v] & A
            check(len(incoming) == 1)
            rest = stars[v] - incoming
            out = [edge for edge in rest if edge[1] == axis]
            check(len(out) == 1)
            other[v] = out[0]
        return other

    def cauchy(branches):
        """One allocation by multiplicity. Return the gain at each parent."""
        use = Counter(edge for rest in branches.values() for edge in rest)
        inverse = {edge: Q(1, sum(use[t] for t in rest))
                   for edge, rest in branches.items()}
        return use, inverse

    adj = set().union(*(ends[e] for e in A))
    away = exit_edges(adj)
    first = Counter(t for v in adj for t in stars[v] - A)
    fringe = {}
    for v, edge in away.items():
        outer, = ends[edge] - {v}
        fringe[edge] = stars[outer] - {edge}
    second, extra = cauchy(fringe)
    check(not (set(second) & (set(first) | A)))
    check(len(fringe) == 2*n and set(extra.values()) == {Q(1, 9)})
    sums = {sum(Q(first[t], 1+extra.get(t, 0)) for t in stars[v] - A) for v in adj}
    denom, = sums
    eta = denom/(denom+2)
    check(eta == Q(89, 109))

    for i in sorted(A):
        near = Counter(t for v in ends[i] for t in stars[v] - {i})
        check(len(near) == 10)
        branches = {}
        for e in near:
            w, = ends[e] - ends[i]
            branches[e] = stars[w] - {e}
        uses, income = cauchy(branches)
        check(not (set(uses) & (set(near) | {i})))
        check(Counter(uses.values()) == {1: 42, 2: 4})
        check({k for k in uses if uses[k] == 2} == set(uses) & A)
        check(Counter(income.values()) == {Q(1, 6): 8, Q(1, 5): 2})
        gamma = 1+sum(1/sum(1/(1+income[e]) for e in stars[v]-{i}) for v in ends[i])
        check(gamma == Q(263, 179))
    return n, eta, gamma, sum(counts.values()), crossed, sum(x*x for x in counts.values())


if __name__ == "__main__":
    print("L per-axis roots eta gamma V_incidence perpendicular grad2_cap")
    for L in range(6, 11):
        values = {expand(L, d) for d in range(3)}
        row, = values
        print(L, *row)
