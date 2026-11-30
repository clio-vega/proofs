import sys
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1')
from common import *
from crys import word_cells
from collections import Counter
st=Counter()
N=int(sys.argv[1]); mn=int(sys.argv[2]) if len(sys.argv)>2 else 1
def rum(T, twos):
    stack=0; un=[]
    for x in word_cells(T):
        if T[x]==2:
            if x in twos: stack+=1
        else:
            if stack: stack-=1
            else: un.append(x)
    return un[-1] if un else None
for lam,mu,nt,T,c in census(N,mn):
    if len(lam)!=2: continue
    b_=mosaic_of(T,nt); A=sorted(b_.nest[0]['pos'])
    a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
    if bb==0 or a==bb: continue
    X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0]); y=(a-1,0)
    rest=[(c,0) for c in range(a-2,-1,-1)]
    LA,_=peel(b_,X+[y]+rest); xA=set(LA[:bb])
    Tt={**{p:2 for p in LA[:bb]},**{p:1 for p in LA[bb:]}}
    for i in range(bb+1):
        o=X[:i]+[y]+X[i:]+rest; L,_=peel(b_,o); G=set(L[:bb+1])
        q=(G-xA).pop() if (xA<G and len(G-xA)==1) else None
        st['n']+=1
        st['H']+= q==rum(Tt,set(LA[i:bb]))
        st['ctl first i']+= q==rum(Tt,set(LA[:i]))
        st['y lands at q (vs another rhombus)']+= q==L[i]
print(dict(st))
