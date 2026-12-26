"""Enumerate even-incidence connected multisets for a pair of corner probes."""
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'paths'))
from shape import check, box
from run_corners import corner_labels


def pop(mask):
    while mask:
        bit = mask&-mask
        mask -= bit
        yield bit.bit_length()-1


def connected(masks):
    left = list(masks)
    component = left.pop()
    while left:
        for i, edges in enumerate(left):
            if component&edges:
                component |= left.pop(i)
                break
        else:
            return False
    return True


class Section:
    def __init__(self,width,bc):
        ne,faces,_,_ = box(width,bc)
        self.words = [tuple(w) for _,w in faces]
        self.sign = [a for a,_ in faces]
        self.masks = [sum(1<<(abs(i)-1) for i in w) for w in self.words]
        self.star = [[] for _ in range(ne)]
        for p,mask in enumerate(self.masks):
            for i in pop(mask):
                self.star[i].append(p)
        check(all(len(s)==4 for s in self.star),'four incident faces')
        self.probes = []
        for row in corner_labels(bc+'-'+str(width)).splitlines():
            a,b,e,f,c = map(int,row.split())
            if b==0:
                mask = (1<<(abs(e)-1)) | (1<<(abs(f)-1))
                p = self.masks.index(mask)
                check(self.sign[p]==c and a==len(self.probes),'corner orientation')
                # Equal-time corner word in the orientation used in the sampler.
                self.words[p] = (-e,f)
                self.probes.append(p)
        check(len(self.probes)==3,'planes')

    def fillers(self,mask,start,budget):
        """Peel until zero parity. Closed components added separately."""
        todo = [(mask,start)]
        seen = set()
        while todo:
            leftovers,chosen = todo.pop()
            if chosen in seen:
                continue
            seen.add(chosen)
            if not leftovers:
                yield chosen
                continue
            if leftovers.bit_count()>4*(budget-len(chosen)):
                continue
            i = min(pop(leftovers),key=lambda x:sum(y not in chosen for y in self.star[x]))
            for p in self.star[i]:
                if p not in chosen:
                    todo.append((leftovers^self.masks[p],chosen|{p}))

    @lru_cache(None)
    def cycles(self,budget):
        unique = set()
        for p,mask in enumerate(self.masks):
            unique.update(self.fillers(mask,frozenset([p]),budget))
        return sorted(unique,key=lambda u:(len(u),sorted(u)))

    def oddsets(self,mask,budget):
        seeds = set(self.fillers(mask,frozenset(),budget))
        cycles = self.cycles(budget)
        for cycle in cycles:
            extra = set()
            for s in seeds:
                if len(s)+len(cycle)<=budget and s.isdisjoint(cycle):
                    extra.add(s|cycle)
            seeds |= extra
        return seeds

    def generate(self,a,b,n):
        p,q = self.probes[a],self.probes[b]
        parity = self.masks[p]^self.masks[q]
        for s in sorted(self.oddsets(parity,n),key=lambda u:(len(u),sorted(u))):
            if (n-len(s))%2:
                continue
            # Paired additions leave parity unchanged. Grow around any current
            # component and check connectedness at the end.
            choices = {tuple(sorted(s))}
            for _ in range((n-len(s))//2):
                new = set()
                for term in choices:
                    candidates = {t for i in (p,q)+term for e in pop(self.masks[i]) for t in self.star[e]}
                    for t in candidates:
                        new.add(tuple(sorted(term+(t,t))))
                choices = new
            for term in sorted(choices):
                w = [self.masks[t] for t in (p,q)+term]
                if not connected(w):
                    continue
                parity_check = 0
                for face in w:
                    parity_check ^= face
                check(parity_check==0 and len(term)==n,'parity/size')
                yield term

    def signature(self,a,b,term):
        faces = [self.probes[a],self.probes[b],*term]
        c = Counter(i for p in faces for i in pop(self.masks[p]))
        return ''.join(str(x) for x in sorted(c.values(),reverse=True) if x>2) or '-'


if __name__=='__main__':
    s = Section(3,'flat')
    for n in range(7):
        print('cycles',n,Counter(map(len,s.cycles(n))),flush=True)
        for i,j in [(0,0),(1,1),(0,1),(0,2)]:
            terms = list(s.generate(i,j,n))
            check(len(terms)==len(set(terms)), 'duplicates')
            print(i,j,n,len(terms),dict(Counter(s.signature(i,j,t) for t in terms)),flush=True)
