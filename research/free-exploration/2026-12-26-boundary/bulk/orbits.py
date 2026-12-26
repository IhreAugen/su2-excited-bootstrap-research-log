"""Identify embedded multisets with the same signed square words."""
from collections import Counter,defaultdict
from supports import signed,supports,check


def orient(word,edge):
    for rev in (word,tuple(-j for j in word[::-1])):
        k=rev.index(edge) if edge in rev else -1
        if k>=0:
            return rev[k:]+rev[:k]
    raise ValueError('shared edge')


def canonical(words):
    faces=Counter(words)
    first=max(faces.values())
    def encode(word,mapping):
        code=[]
        for k in word:
            s=1 if k>0 else -1
            z=mapping.setdefault(abs(k),s*(len(mapping)+1))
            code.append(z*s)
        return tuple(code)

    def finish(unseen,labels):
        if not unseen:
            return ()
        ea=min((abs(labels[abs(e)]),abs(e)) for w in unseen for e in w if abs(e) in labels)[1]
        edge=ea if labels[ea]>0 else -ea
        choices=[]
        for w in unseen:
            if edge in w or -edge in w:
                mapping=labels.copy()
                code=encode(orient(w,edge),mapping)
                choices.append(((-faces[w],code),w,mapping))
        mincode=min(c for c,w,mapping in choices)
        suffix=min(finish(unseen-{w},mapping) for c,w,mapping in choices if c==mincode)
        return (mincode,)+suffix

    best=None
    left=set(faces)
    for w in faces:
        if faces[w]!=first:
            continue
        for rev in (w,tuple(-j for j in w[::-1])):
            for i in range(4):
                labels={}
                code=encode(rev[i:]+rev[:i],labels)
                row=((-first,code),)+finish(left-{w},labels)
                if best is None or row<best:
                    best=row
    return tuple(w for count,w in best for _ in range(-count))


def blocks(nmax):
    for kind,n,terms in supports(nmax):
        family=defaultdict(list)
        for faces,count in terms:
            family[canonical(signed(faces))].append((faces,count))
        yield kind,n,sorted(family.items())


if __name__=='__main__':
    for kind,n,items in blocks(12):
        print(kind,n,'shapes',sum(len(t) for w,t in items),'words',len(items),flush=True)
        for w,t in items:
            check(canonical(w)==w,'not idempotent')
