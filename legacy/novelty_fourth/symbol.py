"""Canonical fourth-order one-particle matrix, all translation stencils and shape signs."""
from cluster import *
def smul2(u):return {m:2*a for m,a in u.items()}
def matrix(cluster):
    c=Cluster(cluster);x=list(map(smul2,c.face));V=[];W=[];Y=[]
    for a in x:
        v=c.resolve(reduce(mult(c.W,a)),3); w=reduce(mult(c.W,v));y=c.resolve(w,3)
        V.append(v);W.append(w);Y.append(y)
    s=len(x)
    M2=[[inner(x[i],W[j]) for j in range(s)] for i in range(s)]
    Ty=[[inner(V[i],V[j]) for j in range(s)]for i in range(s)]
    z,w0,v0=c.acts({():1},0);vac=z-inner({():1},w0)*inner(v0,v0)
    return [[inner(W[i],Y[j])-sum((M2[i][t]*Ty[t][j]+Ty[i][t]*M2[t][j])/2 for t in range(s))-(vac if i==j else 0)
                    for j in range(s)]for i in range(s)]
def image(ps,perm,signs):
    listed=[]
    for x,i,j in ps:
        a,b=sorted((perm.index(i),perm.index(j)))
        p=[x[h]*s-int(s==-1 and h in (i,j)) for h,s in zip(perm,signs)]
        listed.append((p,a,b))
    corner=[min(p[h] for p,i,j in listed) for h in range(3)]
    return [(tuple(a-b for a,b in zip(p,corner)),i,j) for p,i,j in listed]
@lru_cache(None)
def iso(ps):
    c=canon(ps)
    for perm in permutations(range(3)):
      for signs in product((-1,1),repeat=3):
        v=image(ps,perm,signs)
        if tuple(sorted(v))==c:return c,[c.index(a) for a in v]
    raise ArithmeticError('missing isometry')
def build():
    p=((0,0,0),0,1);wt={}; collected=[];layer={frozenset([p])}
    for level in range(3):
        st=defaultdict(F);nextlayer=set()
        for fc in sorted(layer,key=lambda v:tuple(sorted(v))):
            cols=tuple(sorted(fc));key,inds=iso(cols)
            if key not in wt:
                m=matrix(key)
                for n in range(1,len(key)):
                    for sub in combinations(range(len(key)),n):
                        ck,per=iso(tuple(key[i]for i in sub))
                        if ck not in wt:continue
                        for i,ii in zip(sub,per):
                            for j,jj in zip(sub,per):m[i][j]-=wt[ck][ii][jj]
                if m!=list(map(list,zip(*m))):raise ArithmeticError('lack of Hermiticity')
                wt[key]=m
            j=inds[cols.index(p)]
            for z,i in zip(cols,inds):st[z]+=wt[key][i][j]
            nextlayer.update(fc|{z} for a in fc for z in adj(a)-fc)
        layer=nextlayer;collected.append(st)
    faces=[(1,((0,0,0),0,1)),(-1,((0,0,1),0,1)),(2,((0,0,0),0,2)),(-2,((0,1,0),0,2)),(3,((0,0,0),1,2)),(-3,((1,0,0),1,2))]
    cube=defaultdict(F)
    for dz in (0,-1):
        shifted=[(u,((x,y,z+dz),i,j))for u,((x,y,z),i,j) in faces]
        root=next(u for u,p0 in shifted if p0==p)
        def ele(pre):
            n=sum(a!=-b and ((a in pre)!=(b in pre))for a,b in combinations([u for u,_ in shifted],2))
            return F(3*n,4)
        for perm in permutations([u for u,x in shifted if u!=root]):
            chain=(root,)+perm
            zs=[3-ele(chain[:h])for h in (2,3,4)]
            dst=dict(shifted)[perm[-1]]
            cube[dst]+=F(1,256)/(zs[0]*zs[1]*zs[2])
    collected.append(cube);out=defaultdict(F)
    for c in collected:
        for d,z in c.items():out[d]+=z
    require(sum(out.values())==F(-12097402853,63567504000),'independent scalar sum')
    return dict(one_column=[[k,str(v)] for k,v in sorted(out.items()) if v],
                column_sum=str(sum(out.values())),column_l1=str(sum(map(abs,out.values()))))
if __name__=='__main__':print(json.dumps(build(),indent=2))
