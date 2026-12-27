"""Independent direct polynomial test, and a finite dual-path enumeration."""
from fractions import Fraction as F
from math import comb
from itertools import product


def polynomial(n=11):
    # d=2 active transverse rotors. t=|W| is the radial variable.
    a, b, c = F(19, 1440), F(17, 18), F(21, 100)
    p = [F(1), F(0)]
    for j in range(n-1):
        source = b*p[j-1] if j else 0
        p.append(((a*j*(j+2)-c)*p[j] + source)/(a*(j+1)*(j+2)))
    bernstein = [sum(p[j]*comb(i, j)/comb(n, j) for j in range(i+1)) for i in range(n+1)]
    if min(bernstein) <= F(1, 6):
        raise ArithmeticError("nonpositive test")
    residual = [F(0)]*(n+2)
    for j, w in enumerate(p):
        if j >= 2:
            residual[j-2] -= a*j*(j-1)*w
        residual[j] += (a*j*(j+2)-c)*w
        residual[j+1] += b*w
    u, v, w = residual[-3:]
    if any(residual[:-3]) or not (u > 1 and w > 6 and 4*u*w-v*v > 16):
        raise ArithmeticError("negative residual")
    print("degree", n, "minimum Bernstein coefficient", min(bernstein))
    print("residual after x^%d" % (n-1), *residual[-3:])
    print("four times product minus square", 4*u*w-v*v)
    f = F(17,18)*F(3,50)-2*F(23373,100000)/18+c
    if f <= F(6,25):
        raise ArithmeticError("horizontal")
    print("weaker rotor bound still gives", f)


def reaches(edges, start, end):
    graph = {}
    for x, y in edges:
        graph.setdefault(x, []).append(y)
        graph.setdefault(y, []).append(x)
    seen, queue = set(start), list(start)
    while queue:
        v = queue.pop()
        if v in end:
            return True
        for w in graph.get(v, []):
            if w not in seen:
                seen.add(w)
                queue.append(w)
    return False


def rectangles(w=3, h=3):
    # Vertex times j, temporal gaps [j,j+1]. No mandatory top/bottom bonds.
    vertical = [((i,j),(i,j+1)) for i in range(w) for j in range(h)]
    side = [((i,j),(i+1,j)) for i in range(w-1) for j in range(1,h)]
    bottom, top = ([(i,j) for i in range(w)] for j in (0,h))
    left, right = ([(i,j) for j in range(h+1)] for i in (0,w-1))
    counts = [0]*4
    for bits in product((0,1), repeat=len(vertical)+len(side)):
        used = [e for x,e in zip(bits, vertical+side) if x]
        up = reaches(used, bottom, top)
        across = reaches(used, left, right)
        counts[int(up)+2*int(across)] += 1
        dual = []
        for t, ((i,j), end) in zip(bits, vertical+side):
            if t:
                continue
            if (i,j) == end:
                raise ArithmeticError("loop")
            if i == end[0]:
                dual.append(((i-1,j),(i,j)))
            else:
                dual.append(((i,j-1),(i,j)))
        sides = [((i,j),(i,j+1)) for i in (-1,w-1) for j in range(h-1)]
        between = [e for e in dual if all(0 <= v[0] < w-1 for v in e)]
        dual_across = reaches(dual+sides, [(-1,0)], [(w-1,0)])
        dual_up = reaches(between, [(i,0) for i in range(w-1)], [(i,h-1) for i in range(w-1)])
        if dual_up == across or dual_across == up:
            raise ArithmeticError((bits, up, across))
    print("planar primal/dual alternatives", w, h, sum(counts), counts)


if __name__ == "__main__":
    polynomial()
    rectangles()
