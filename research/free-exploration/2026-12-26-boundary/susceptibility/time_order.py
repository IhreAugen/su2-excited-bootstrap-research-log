"""Independent ordered-time check of corner cumulants.

No log-vacuum recursion, no symbolic trace rules. Expand the free kinetic
resolvent by time ordering; sum quaternion components as signed counts.
The explicit single-edge propagator used here requires multiplicity <= 4.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, product, permutations
from math import factorial, prod

# Quaternions 1,i,j,k are i^x j^z, numbered x+2z.
def sign(x,y):
    a,b = x&1,x>>1
    c,d = y&1,y>>1
    return -1 if (a*c+b*d+b*c)%2 else 1


def require(ok, note):
    if not ok:
        raise ArithmeticError(note)


def colors(words, vector, connections):
    """Pairing identifies the two coordinate labels along each connection.

    Eliminate a spanning forest by the XOR needed for a real product.
    Each remaining assignment is summed with its actual noncommutative sign.
    """
    n = len(words)
    entries = {}
    forest = [[] for _ in words]
    chords = []
    groups = list(range(n))
    for m,(i,j,e) in enumerate(connections):
        entries[i,e] = entries[j,e] = m
        if groups[i]==groups[j]:
            chords.append((i,j,m))
            continue
        forest[i].append((j,m))
        forest[j].append((i,m))
        x,y = groups[j],groups[i]
        groups = [y if k==x else k for k in groups]
    roots = sorted(set(groups))
    order = []
    def visit(i,parent):
        for j,m in forest[i]:
            if j!=parent:
                visit(j,i)
                order.append((j,i,m))
    for r in roots:
        visit(r,-1)
    graph = [[(entries[i,abs(e)],e<0) for e in w] for i,w in enumerate(words)]
    ans = 0
    for seed in product(range(4),repeat=len(chords)):
        need = list(vector)
        values = [None]*len(connections)
        for (i,j,m),q in zip(chords,seed):
            values[m] = q
            need[i] ^= q
            need[j] ^= q
        for i,j,m in order:
            values[m]=need[i]
            need[j] ^= need[i]
        if any(need[r] for r in roots):
            continue
        v = 1
        for i,rows in enumerate(graph):
            u = 0
            for m,reverse in rows:
                q = values[m]
                v *= sign(u,q)
                if reverse and q:
                    v = -v
                u ^= q
            require(u==vector[i],'coordinate parity')
            # Vector mark extracts the +i component, scalar mark the real one.
        ans += v
    return ans


def even(words):
    return all(n%2==0 for n in Counter(abs(k) for w in words for k in w).values())


def occurrence(words):
    at = defaultdict(list)
    for i,w in enumerate(words):
        for e in w:
            at[abs(e)].append(i)
    return sorted((tuple(v),e) for e,v in at.items())


@lru_cache(None)
def time_weights(n, incidences):
    """Group the ordered gaps by their free energies in units of 1/4."""
    links = [sum(1<<j for j in slot) for slot in incidences]
    quadruples = [m for m in links if m.bit_count()==4]
    options = list(product((0,1),repeat=len(quadruples)))
    # Index the earliest pair by the partner of the first occurrence.
    early = []
    for slot in (s for s in incidences if len(s)==4):
        bits = sum(1<<j for j in slot)
        group = {}
        for index,v in enumerate(slot[1:]):
            small = (1<<slot[0])|(1<<v)
            group[small] = group[bits^small] = index
        early.append(group)
    values,types = {},{}
    for mask in range(1,(1<<n)-1):
        base = 3*sum((mask&t).bit_count()%2 for t in links)
        middle = [i for i,t in enumerate(quadruples) if (mask&t).bit_count()==2]
        values[mask] = [base+8*sum(o[i] for i in middle) for o in options]
        types[mask] = [(i,early[i][mask&quadruples[i]]) for i in middle]
    tables = Counter()
    for order in permutations(range(n)):
        mask = 0
        labels = [None]*len(quadruples)
        cuts = []
        for i in order[:-1]:
            mask |= 1<<i
            cuts.append(values[mask])
            for j,l in types[mask]:
                labels[j]=l
        labels = tuple(labels)
        for o,energies in zip(options,zip(*cuts)):
            if 0 not in energies:  # reduced resolvent annihilates the constant
                tables[labels,o,tuple(sorted(energies))]+=1
    return tables


@lru_cache(None)
def inverse_series(energies,order):
    # Product of (E+z)^(-1), truncated at the needed order in z.
    vals = [Q(1)]+[Q()]*order
    for e in energies:
        b = Q(4,e)
        vals[0] *= b
        for j in range(1,order+1):
            vals[j] = b*(vals[j]-vals[j-1])
    return tuple(vals)


@lru_cache(None)
def ordered(words, vector, degree):
    slots = occurrence(words)
    fixed = []
    options = []
    for row,link in slots:
        if len(row)==2:
            fixed.append((*row,link))
        else:
            require(len(row)==4,'multiplicity')
            choices = []
            for other in row[1:]:
                u,v = sorted(set(row)-{row[0],other})
                choices.append(((row[0],other,link),(u,v,link)))
            options.append(choices)
    traces = {}
    for pairing in product(range(3),repeat=len(options)):
        bonds = fixed+[pair for c,t in zip(options,pairing) for pair in c[t]]
        traces[pairing]=colors(words,vector,bonds)
    cache = {}
    table = time_weights(len(words),tuple(s for s,e in slots))
    ans = [Q()]*(degree+1)
    for (labels,signal,energies),freq in table.items():
        if (labels,signal) not in cache:
            color = Q()
            for pairing,total in traces.items():
                factor = Q(total,4**len(fixed))
                for early,mode,paired in zip(labels,signal,pairing):
                    # Haar/constant sector or degree-two harmonic.
                    a0 = Q(int(early==paired),16)
                    factor *= Q(1,24)-a0 if mode else a0
                color += factor
            cache[labels,signal] = color
        coeff = cache[labels,signal]*freq
        if coeff:
            for j,b in enumerate(inverse_series(energies,degree)):
                ans[j]+=coeff*b
    return tuple(ans)


def cut_partitions(words,available):
    if not available:
        yield ()
        return
    first = min(available)
    rest = sorted(available-{first})
    for bits in range(1<<len(rest)):
        blob = (first,)+tuple(i for k,i in enumerate(rest) if bits&(1<<k))
        if not even([words[i] for i in blob]):
            continue
        for other in cut_partitions(words,available-set(blob)):
            yield (blob,)+other


def energy_coefficient(words,vec):
    """Implicit scalar resolvent equation via labeled set partitions."""
    ans = Q()
    for parts in cut_partitions(words,set(range(len(words)))):
        m = len(parts)-1
        v = [Q(1)]+[Q()]*m
        for b in parts:
            t = ordered(tuple(words[i] for i in b),tuple(vec[i] for i in b),m)
            v = [sum(v[i]*t[j-i] for i in range(j+1)) for j in range(m+1)]
        ans+=factorial(m)*v[-1]
    return ans


def check_one(s,a,b,term,imag):
    ids = (s.probes[a],s.probes[b])+term
    words = [s.words[p] for p in ids]
    vec = [int(imag),int(imag)]+[0]*len(term)
    val = energy_coefficient(words,vec)
    return val*prod(s.sign[i] for i in ids)/prod(factorial(n) for n in Counter(term).values())


def independent_small_sets(s,a,b,n):
    # Meet at the parity of two half lists. Includes repeats.
    from surfaces import connected
    target = s.masks[s.probes[a]]^s.masks[s.probes[b]]
    def generate(length):
        for t in combinations_with_replacement(range(len(s.masks)),length):
            mask = 0
            for i in t:
                mask ^= s.masks[i]
            yield mask,t
    lookup = defaultdict(list)
    for k,t in generate(n//2):
        lookup[k].append(t)
    ans = set()
    for k,t in generate(n-n//2):
        for u in lookup.get(k^target,()):
            row = u+t
            if row!=tuple(sorted(row)):
                continue
            if connected([s.masks[i] for i in (s.probes[a],s.probes[b])+row]):
                ans.add(row)
    return ans


if __name__=='__main__':
    from surfaces import Section
    from log_energy import coefficient
    s = Section(3,'flat')
    for a,b,maxorder in [(0,0,2),(0,1,5),(0,2,4)]:
        for n in range(maxorder+1):
            m = list(s.generate(a,b,n))
            if n<=4:
                require(independent_small_sets(s,a,b,n)==set(m),'meet-in-middle geometry')
            for imag in (False,True):
                total = Q()
                for t in m:
                    val = check_one(s,a,b,t,imag)
                    require(val==coefficient(s,a,b,t,imag),str((a,b,t,imag,val,coefficient(s,a,b,t,imag))))
                    total += val
                print('termwise OK',a,b,n,'imag',int(imag),'terms',len(m),'sum',total,flush=True)
