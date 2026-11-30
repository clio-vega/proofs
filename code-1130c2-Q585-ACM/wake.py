import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1')
from common import *
from collections import Counter
def tiling(b): return frozenset((k,frozenset(vs)) for k,vs in b.tiles.values())
def send(b, ij, rec=None):
    info=b.nest[0]; d=unit_dir(info['w']); t=info['pos'].pop(ij)
    if rec is not None:
        orig=b.remove
        def rm(tt):
            kv=orig(tt); 
            if kv[0]!='rh': rec.add(frozenset(kv[1]))
            return kv
        b.remove=rm
    R,X,ij2,st_=b.journey(t,0,d)
    if rec is not None: del b.remove
    return R
st=Counter()
if __name__=='__main__':
    N=int(sys.argv[1])
    for lam,mu,nt,T,c in census(N):
        if len(lam)!=2: continue
        b0=mosaic_of(T,nt); A=sorted(b0.nest[0]['pos'])
        a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
        if bb==0 or a==bb: continue
        X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0]); y=(a-1,0)
        for i in range(1,bb+1):
            Mi=copy.deepcopy(b0)
            for x in X[:i-1]: send(Mi,x)
            wx=set(); wy=set()
            bx=copy.deepcopy(Mi); send(bx,X[i-1],wx)
            by=copy.deepcopy(Mi); send(by,y,wy)
            b1=copy.deepcopy(Mi); send(b1,X[i-1]); send(b1,y)
            b2=copy.deepcopy(Mi); send(b2,y); send(b2,X[i-1])
            same=tiling(b1)==tiling(b2); disj=not (wx&wy)
            st['n']+=1; st['tiling same']+=same; st['wakes disjoint']+=disj
            st['K same<=>disjoint']+= same==disj
            st['same & intersect']+= same and not disj
            st['differ & disjoint']+= (not same) and disj
    print(dict(st))
