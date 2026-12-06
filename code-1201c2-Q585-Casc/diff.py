# contested pairs: compare boards M_xy (x1 then y) and M_yx (y then x1); and the ends of the full X-runs
import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0,'/home/clio/projects/proofs/code-1130c2-Q585-ACM')
from common import *
from crys import word_cells
from wake import send
from solo import boxes
from collections import Counter
def tiles(b): return set((k, frozenset(vs)) for k, vs in b.tiles.values())
st=Counter(); D=Counter()
N=int(sys.argv[1]); mn=int(sys.argv[2]) if len(sys.argv)>2 else 1
for lam,mu,nt,T,c in census(N,mn):
    if len(lam)!=2: continue
    b0=mosaic_of(T,nt); A=sorted(b0.nest[0]['pos'])
    a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
    if bb==0 or a==bb: continue
    X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0]); y=(a-1,0)
    for i in range(1,bb+1):
        Mi=copy.deepcopy(b0)
        for x in X[:i-1]: send(Mi,x)
        Xi=X[i-1:]
        bx=copy.deepcopy(Mi); rx=send(bx,Xi[0]); tx=boxes(bx,[rx])[0]
        by=copy.deepcopy(Mi); ry=send(by,y); ty=boxes(by,[ry])[0]
        if tx!=ty: continue
        bxy=copy.deepcopy(bx); send(bxy,y); byx=copy.deepcopy(by); send(byx,Xi[0])
        t1,t2=tiles(bxy),tiles(byx)
        st['c']+=1
        d=len(t1-t2); D[d]+=1
        # after all of X
        for r in Xi[1:]: send(bxy,r); send(byx,r)
        st['same board after all X']+= tiles(bxy)==tiles(byx)
        D2=len(tiles(bxy)-tiles(byx)); st['sumdiff_after']+=D2
print(dict(st)); print('tile diff sizes after pair', sorted(D.items()))
