"""Independent exhaustive assembly of full low-word dictionaries through radius four."""
from pathlib import Path
from fractions import Fraction
import sys,subprocess,tempfile,math
import numpy as np
from audit_flow import setup,overlap,clauses,move,translate

def symmetries(pts):
    group=[];S=set(pts);u=min(pts)
    for g in range(12):
        v=min(move(p,g)for p in pts);offset=(u[0]-v[0],u[1]-v[1])
        f=lambda p,g=g,o=offset:translate(move(p,g),o)
        if {f(p)for p in pts}==S:group.append(f)
    return group
def packed(rows):return [' '.join(map(str,row))for row in rows]
def geometry(c,old):
    shape=str(c.get('shape','face'));mode=str(c['mode'])
    if shape=='lens4':regions=[old,[translate(p,(1,0))for p in old]]
    elif shape=='face4':regions=[old,[move(p,1)for p in old],[translate(move(p,2),(1,0))for p in old]]
    elif shape=='diamond4':regions=[old,[(1-x,-y)for x,y in old]]
    elif shape=='ball5':regions=[[move(p,g)for p in old]for g in range(6)]
    elif shape=='face':regions=[[translate(p,o)for p in old]for o in [(0,0),(1,0),(1,1)]]
    elif shape=='diamond':regions=[old,[(1-x,-y)for x,y in old]]
    elif shape=='ball4':regions=[[move(p,g)for p in old] for g in range(6)]
    else:raise ValueError(shape)
    pts=sorted(set().union(*map(set,regions)));ix={p:i for i,p in enumerate(pts)};group=symmetries(pts);sm=symmetries(old);si={p:i for i,p in enumerate(old)}
    op=[tuple(si[f(p)]for p in old)for f in sm]
    forms={tuple(r[i]for i in t)for t in op for r in regions}
    images={tuple(g(p)for p in r)for g in group for r in regions}
    assert images<=forms and {frozenset(g(p)for p in regions[0])for g in group}==set(map(frozenset,regions))
    phi={'shift':lambda p:translate(p,(1,0)),'rot':lambda p:move(p,1),'flip':lambda p:(1-p[0],-p[1])}[mode]
    F=[p for p in pts if phi(p)in ix];R=[phi(p)for p in F]
    paired=[tuple(g(p)for p in dom)for g in group for dom in (F,R)]
    for j in [0,1]:
        forms0=set(paired[j::2]);assert all(tuple(h(p)for p in row)in forms0 for h in group for row in forms0)
    return pts,[[ix[p]for p in r]for r in regions],[[ix[p]for p in r]for r in paired]
def entry(pts,sub,flux,c,cut,cap):
    group=symmetries(pts);idx={p:i for i,p in enumerate(pts)};gm=[[idx[h(p)]for p in pts]for h in group];tests=clauses(pts)
    return [f'{len(pts)} {len(sub)} {len(sub[0])}',*packed(sub),str(len(gm)),*packed(gm),
            str(len(tests)),' '.join(map(str,tests)),f'{len(flux)//2} {len(flux[0])}',*packed(flux),
            str(np.count_nonzero(c['value'])),*(f'{int(k) if np.ndim(k)==0 else (int(k[0])+(int(k[1])<<64))} {v}'for k,v in zip(c['nodes'],c['value'])if v),f'{cut} {cap}']
def main(argv):
    fn=Path(argv[0]);here=Path(__file__).resolve().parent;layers=[];unit=1
    while True:
        c=np.load(fn);z=np.load(str(c['source']));u=dict(c);u['value']=c['value']*unit;u['bound']=int(c['bound'])*unit;nextunit=unit*int(c.get('base_mult',1));layers.append((u,int(z['cut'])*nextunit));unit=nextunit
        if str(c.get('shape','face'))=='face':break
        fn=Path(str(z['source']))
    layers.reverse();scale,pts,_,_,sub,table=setup(here/'flux1-2171.json')
    table*=unit;prior=dict(np.load(here/'opt37.npz'));prior['value']=prior['value']*unit;seq=[(pts,sub,overlap(pts,(1,0)),prior,2**61)]
    for c,cap in layers:
        pts,sub,flux=geometry(c,pts);scale*=len(sub)*int(c.get('base_mult',1));assert scale==int(c['scale'])
        seq.append((pts,sub,flux,c,2**61 if bool(c.get('full',False))else cap))
    equality_output=(Path(argv[2]).resolve() if len(argv)==3 and argv[1]=='--tight' else None)
    cut=int(seq[-1][3]['bound']);expected=Fraction(cut,scale)
    if equality_output is not None:cut+=1
    stages=[]
    for pts,sub,flux,c,cap in reversed(seq):
        stages.append(entry(pts,sub,flux,c,cut,cap))
        if len(pts)>37:cut=(cut+len(sub)-1)//len(sub)
    lines=[str(len(stages))]+[t for group in reversed(stages)for t in group]
    with tempfile.TemporaryDirectory()as tmp:
        p=Path(tmp);table.tofile(p/'table')
        np.savez(p/'base.npz',d=(1,0),scale=int(prior['scale']),cut=(cut+unit-1)//unit,bound=0,nodes=np.array([],np.uint64),value=np.array([],np.int64))
        subprocess.run([sys.executable,str(here/'audit_flow.py'),str(here/'flux1-2171.json'),str(p/'base.npz'),'--dump',str(p/'seed')],check=True)
        subprocess.run(['c++','-std=c++17','-O3',str(here/'check_wide.cpp'),'-o',str(p/'check')],check=True)
        subprocess.run([str(p/'check'),str(p/'table'),str(p/'seed')]+([str(equality_output)]if equality_output is not None else []),input='\n'.join(lines)+'\n',text=True,check=True)
    print('independently certified triangular local locating-domination density',expected,float(expected),flush=True)
if __name__=='__main__':main(sys.argv[1:])
