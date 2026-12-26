"""Check the folded-wire incidence statements directly on labelled tori."""
from collections import Counter, defaultdict
from itertools import combinations, product


def require(test, detail):
    if not test:
        raise ValueError(detail)


def choices(n):
    # Digit +1: move top, -1: move bottom, 0: unpaired normal step.
    for pairing in product((0, 1, -1), repeat=n):
        if all(not p or not pairing[i-1] for i, p in enumerate(pairing)):
            yield pairing


def inspect(n, pairing, width=6):
    sizes = (width, width, n)
    verts = list(product(*(range(i) for i in sizes)))
    directions = range(3)
    def next_vertex(v, d):
        return tuple((k+(i == d))%sizes[i] for i,k in enumerate(v))

    mobile = {}
    removed = set()
    units = {}
    for v in verts:
        z = v[2]
        if pairing[z]:
            removed.add((v, 2))
            w = next_vertex(v, 2)
            mobile[w if pairing[z] > 0 else v] = v
            for a in [0, 1]:
                units[w, a] = (v, a)
    actions = defaultdict(list)
    endpoints = defaultdict(list)
    used = set()
    for v in verts:
        for d in directions:
            if (v,d) in removed:
                continue
            unit = units.get((v,d), (v,d))
            used.add(unit)
            for w in (v, next_vertex(v,d)):
                if w in mobile:
                    actions[mobile[w]].append(unit)
                    endpoints[unit].append(mobile[w])
    for key in mobile.values():
        require(len(actions[key]) == len(set(actions[key])) == 5, (n, pairing, key))
    require(all(len(v) <= 2 for v in endpoints.values()), 'rotation')
    folded = {}
    for v,a in removed:
        folded[next_vertex(v,a)] = v
    edges = {u:frozenset(folded.get(v,v) for v in (u[0], next_vertex(*u))) for u in used}
    require(all(len(edge)==2 for edge in edges.values()), 'loop')
    require(len(set(edges.values())) == len(used), 'parallel bond')
    degree, multiplicity = Counter(), Counter()
    count = 0
    for v in verts:
        for a,b in combinations(directions, 2):
            sides = [(v,a), (v,b), (next_vertex(v,a), b), (next_vertex(v,b), a)]
            if any(e in removed for e in sides):
                count += 1
                require(sum(e in removed for e in sides) == 2, 'rung')
                continue
            block = frozenset(units.get(e,e) for e in sides)
            require(len(block) == 4, 'repeated cell')
            cycle = Counter(q for u in block for q in edges[u])
            require(set(cycle.values()) == {2}, 'not a closed trail')
            degree.update(block)
            multiplicity[block] += 1
    require(count == 2*len(removed), 'strong face count')
    require(count + sum(multiplicity.values()) == 3*len(verts), 'full face count')
    require(max(degree.values()) <= 6 and max(multiplicity.values()) <= 2, 'incidence')
    return (len(removed),count,sum(multiplicity.values()),
            max(degree.values()), max(multiplicity.values()))


if __name__ == '__main__':
    for n in range(6, 10):
        rows = [inspect(n,p) for p in choices(n)]
        print('6 x 6 x', n, 'oriented pairings',len(rows),
              'checked faces',sum(r[1]+r[2] for r in rows),
              'max incidence & multiplicity',max(r[3] for r in rows),max(r[4] for r in rows))
    # Deliberately test a geometry outside the theorem.
    try:
        inspect(4, (1,0,1,0))
    except ValueError as err:
        require(str(err) == 'parallel bond',err)
        print('height four full matching ruled out by',str(err))
    else:
        raise ValueError('missed a two-edge cycle')
