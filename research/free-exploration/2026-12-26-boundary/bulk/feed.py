"""Feed only geometry labels to route.cpp. There is no reference lookup."""
import argparse
import csv
import sys


def run(path,part,parts,maximum):
    with open(path) as f:
        for index,r in enumerate(csv.DictReader(f)):
            if index%parts!=part:
                continue
            if 'squares' in r:
                n=int(r['order'])
                label=int(r['id'])
                raw=r['squares']
                size=int(r['length'])
            else:
                n=int(r['n'])
                label=index
                raw=r['signed_words']
                size=0
            if n<=maximum:
                words=[w.split('.') for w in raw.split()]
                if len(words)!=n or {len(w) for w in words}!={4} or index!=label:
                    raise ValueError(index)
                print(index,size,n,*(int(z) for w in words for z in w))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('path')
    parser.add_argument('--part',type=int,default=0)
    parser.add_argument('--parts',type=int,default=1)
    parser.add_argument('--order',type=int,default=14)
    args=parser.parse_args()
    if not 0<=args.part<args.parts:
        parser.error('bad part')
    run(args.path,args.part,args.parts,args.order)
