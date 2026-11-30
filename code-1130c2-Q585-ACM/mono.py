import sys
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1')
from common import *
from crys import unmatched
from acm_rho import rho
from collections import Counter
st=Counter()
N=int(sys.argv[1]); mn=int(sys.argv[2]) if len(sys.argv)>2 else 1
for lam,mu,nt,T,c in census(N,mn):
    if len(lam)!=2: continue
    b_=mosaic_of(T,nt); A=sorted(b_.nest[0]['pos'])
    a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
    X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0])
    W=sorted([x for x in A if x[1]==0 and x[0]<bb],key=lambda x:-x[0])
    Ys=[(c,0) for c in range(a-1,bb-1,-1)]
    F={}
    for j in range(0,a-bb+1):
        L,_=peel(b_,Ys[:j]+X+Ys[j:]+W); F[j]=set(L[:j+bb])
    LA,_=peel(b_,X+Ys+W)
    Tt={**{p:2 for p in LA[:bb]},**{p:1 for p in LA[bb:]}}
    ui,_=unmatched(Tt,1)
    st['n']+=1
    for j in range(1,a-bb+1):
        st['M steps']+=1; st['M F_{j-1} < F_j']+= F[j-1]<F[j]
    for j in range(0,a-bb+1):
        st['C n']+=1; st['C']+= F[j]==set(LA[:bb])|set(ui[len(ui)-j:] if j else [])
    _,Riii=readout(b_,0,-1,'W'); _,K=readout(b_,0,-1,'S')
    cands=rho(dict(Riii),2)
    st["K1' kappa=rho(Riii)"]+= len(cands)==1 and norm(cands[0])==norm(K)
print(dict(st))
