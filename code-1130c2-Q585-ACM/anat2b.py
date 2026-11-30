import sys
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1')
from common import *
from crys import unmatched
from collections import Counter
st=Counter(); pats=Counter(); exs={}
N=int(sys.argv[1]); mn=int(sys.argv[2]) if len(sys.argv)>2 else 1
for lam,mu,nt,T,c in census(N,mn):
    if len(lam)!=2: continue
    b_=mosaic_of(T,nt); A=sorted(b_.nest[0]['pos'])
    bb=sum(1 for i,j in A if j==1)
    X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0])
    Ys=sorted([x for x in A if x[1]==0 and x[0]>=bb],key=lambda x:-x[0])
    W=sorted([x for x in A if x[1]==0 and x[0]<bb],key=lambda x:-x[0])
    LA,_=peel(b_,X+Ys+W); LB,_=peel(b_,Ys+X+W)
    nx,ny=len(X),len(Ys)
    SA=[set(LA[:nx]),set(LA[nx:nx+ny]),set(LA[nx+ny:])]
    SB=[set(LB[ny:ny+nx]),set(LB[:ny]),set(LB[ny+nx:])]  # xB,yB,wB
    M=tuple(tuple(len(p&q) for q in SA) for p in SB)
    key=(M,)
    pats[(lam,M)]+=1; exs.setdefault((lam,M),(mu,nt))
    st['n']+=1; st['wB∩xA=∅']+= not (SB[2]&SA[0])
    Tt={**{p:2 for p in SA[0]},**{p:1 for p in SA[1]|SA[2]}}
    ui,uj=unmatched(Tt,1)
    st['unmatched1(T) == yB-part? (yB∪xB minus xA == ui)']+= (SB[0]|SB[1])-SA[0]==set(ui)
print(dict(st))
for k,v in sorted(pats.items()): print(k,v,exs[k])
