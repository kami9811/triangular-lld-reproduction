"""Enumerate overlapping six-neighbor extensions of a hexagon patch."""
from collections import Counter
from pathlib import Path
import json,sys,time
base=Path(__file__).resolve().parent
def ball(r):return [(x,y)for x in range(-r,r+1)for y in range(-r,r+1)if abs(x-y)<=r]
def move(p,g):
    x,y=p
    if g>=6:x,y=y,x
    for _ in range(g%6):x,y=x-y,x
    return x,y
def repgroup(pts):
    ids={q:i for i,q in enumerate(pts)}
    return [[ids[move(q,g)]for q in pts]for g in range(12)]
def transform(w,ids):
    acc=0
    while w:
        z=w&-w;acc|=1<<ids[z.bit_length()-1];w^=z
    return acc
def extend(pts,words):
    r=max(x for x,y in pts);q=ball(r+1);dest={v:i for i,v in enumerate(q)}
    D=[(0,0),(1,0),(1,1),(0,1),(-1,0),(-1,-1),(0,-1)]
    masks=[];look=[];raw=[];union=0;over=[]
    for dx,dy in D:
        per=[dest[x+dx,y+dy]for x,y in pts];loc=sum(1<<j for j in per)
        masks.append(loc);ov=loc&union;over.append(ov);union|=loc
        cache={}
        enc=[transform(w,per)for w in words];raw.append(enc)
        for w in enc:cache.setdefault(w&ov,[]).append(w&~ov)
        look.append(cache)
    assert union==(1<<len(q))-1
    G=repgroup(pts);G2=repgroup(q);seen=set();out=set()
    def dfs(j,w):
        if j==7:
            for g in G2:out.add(transform(w,g))
            return
        for d in look[j].get(w&over[j],()):dfs(j+1,w|d)
    for i,w in enumerate(words):
        if w in seen:continue
        seen.update(transform(w,g)for g in G)
        dfs(1,raw[0][i])
    return q,sorted(out)
def prune(pts,words):
    D=[(x,y)for x,y in ball(2)if (x>0 or (x==0 and y>0))]
    ids={p:i for i,p in enumerate(pts)}
    tests=[]
    for dx,dy in D:
        loc=[(ids[x,y],ids[x-dx,y-dy])for x,y in pts if(x-dx,y-dy)in ids]
        # Map the two patterns to the same bit coordinates in the left patch.
        left=sum(1<<a for a,b in loc); right=sum(1<<b for a,b in loc)
        perm=[0]*len(pts)
        for a,b in loc:perm[b]=a
        A=[w&left for w in words];B=[transform(w&right,perm)for w in words]
        tests.append((A,B))
    keep=list(range(len(words)))
    while True:
        good=set(keep)
        for A,B in tests:
            a={A[i]for i in keep};b={B[i]for i in keep}
            good.intersection_update(i for i in keep if A[i]in b and B[i]in a)
        if len(good)==len(keep):break
        keep=sorted(good)
    return [words[i]for i in keep]
if __name__=='__main__':
    doc=json.loads((base/sys.argv[1]).read_text());pts=list(map(tuple,doc['cells']));ws=doc['patterns']
    for i in range(int(sys.argv[2])):
        pts,ws=extend(pts,ws);print('R',max(x for x,y in pts),'raw',len(ws),flush=True)
        ws=prune(pts,ws);print('after AC',len(ws),flush=True)
        if len(ws)>100000:break
        (base/(sys.argv[3]+'-'+str(max(x for x,y in pts))+'.json')).write_text(json.dumps({'cells':pts,'patterns':ws},separators=(',',':')))
