"""Verify each anchored word by a signed edge bijection from doubled centers."""
import csv
from collections import Counter,defaultdict
from fractions import Fraction
from pathlib import Path
import sys

bulk=Path(__file__).resolve().parents[1]/'bulk'
sys.path.insert(0,str(bulk))
from geometry_check import decode,center,word,require,images


def witness(faces,row,words):
    left=Counter(faces)
    right=Counter(words)
    val=Counter(m for f in faces for m,s in word(f))
    mult=Counter(abs(z) for w in words for z in w)
    if len(left)!=len(right) or sorted(val.values())!=sorted(mult.values()):
        return False

    def solve(fs,ws,assigned):
        if not fs:
            return not ws
        f=max(fs,key=lambda f:(sum(m in assigned for m,s in word(f)),left[f],f))
        corners=word(f)
        j=next(k for k,(m,s) in enumerate(corners) if m in assigned)
        active=corners[j:]+corners[:j]
        target=active[0][1]*assigned[active[0][0]]
        for w in sorted(ws):
            if left[f]!=right[w]:
                continue
            for orientation in (w,tuple(-x for x in w[::-1])):
                if target not in orientation:
                    continue
                k=orientation.index(target)
                proposed=assigned.copy()
                for (m,s),z in zip(active,orientation[k:]+orientation[:k]):
                    if val[m]!=mult[abs(z)] or proposed.setdefault(m,z*s)!=z*s:
                        break
                else:
                    if len(set(map(abs,proposed.values())))==len(proposed):
                        if solve(fs-{f},ws-{w},proposed):
                            return True
        return False
    for d in (1,-1):
        for j in range(len(row)):
            labels={m:d*(1+(j+d*k)%len(row)) for k,m in enumerate(row) if m is not None}
            if any(val[m]!=mult[abs(k)] for m,k in labels.items()):
                continue
            if sum(int(m is not None) for m in row)!=sum(i in mult for i in range(1,len(row)+1)):
                continue
            if solve(set(left),set(right),labels):
                return True
    return False


def lines(faces):
    links=Counter(m for f in faces for m,s in word(f))
    positions=defaultdict(dict)
    for m in links:
        a,=[k for k,x in enumerate(m) if x%2]
        trans=m[:a]+m[a+1:]
        positions[a,trans][m[a]]=m
    for by_x in positions.values():
        seq=[]
        for i in range(min(by_x),max(by_x)+3,2):
            if i in by_x or seq[-1] is not None:
                seq.append(by_x.get(i))
        yield seq,tuple(sorted(links[e] for e in seq))


def verify(path):
    candidates=defaultdict(list)
    actual={}
    with open(path) as data:
        for row in csv.DictReader(data):
            key=row['order'],row['family'],row['bulk_group']
            idx=int(row['id'])
            size=int(row['length'])
            words=decode(row['squares'])
            mult=Counter(abs(z) for w in words for z in w)
            pattern=tuple(sorted(mult[e] for e in range(1,size+1)))
            candidates[key,pattern].append((idx,words))
            require(idx not in actual and len(words)==int(key[0]),idx)
            actual[idx]=Fraction(row['weight'])
    found=Counter()
    checked=Counter()
    with (bulk/'shapes.csv').open() as f:
        for item in csv.DictReader(f):
            key=item['n'],item['family'],item['group']
            faces=tuple(map(center,decode(item['faces'])))
            orbit=images(faces)
            count=0
            for line,pattern in lines(faces):
                choices=candidates[key,pattern]
                matches=[idx for idx,words in choices if witness(faces,line,words)]
                require(len(matches)==1,(key,line,matches))
                found[matches[0]]+=Fraction(len(orbit),3)
                count+=1
                checked[int(key[0])]+=1
            # Number of distinct physical placements now counted in just one direction.
            places=sum(len({(y,z) for f in fig for (x,y,z),s in word(f) if x%2}) for fig in orbit)
            require(3*places==count*len(orbit),('translations',key))
    require(dict(found)==actual,'weights')
    print('rooted words verified',len(found),'total placement weight',sum(found.values()))
    for order,n in sorted(checked.items()):
        print(order,n,'signed witnesses')


if __name__=='__main__':
    verify(sys.argv[1] if len(sys.argv)>1 else 'rows.csv')
