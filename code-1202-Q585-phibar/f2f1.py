"""PROVE 12-02 c1: test W_B = f_2 f_1 T (order-B landing, labels rest->1, X->2, y->3)."""
import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0,'/home/clio/projects/proofs/code-1130c2-Q585-ACM')
from common import *
from crys import word_cells, f, unmatched
from wake import send
from collections import Counter
st=Counter(); N=int(sys.argv[1]); mn=int(sys.argv[2]) if len(sys.argv)>2 else 1
for lam,mu,nt,T0,c in census(N,mn):
    if len(lam)!=2: continue
    b0=mosaic_of(T0,nt); A=sorted(b0.nest[0]['pos'])
    a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
    if bb==0 or a==bb: continue
    X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0]); y=(a-1,0)
    for lv in range(1,bb+1):
        Mi=copy.deepcopy(b0)
        for x in X[:lv-1]: send(Mi,x)
        Xi=X[lv-1:]; rest=[(c_,0) for c_ in range(a-2,-1,-1)]
        LR_,_=peel(Mi,Xi+[y]+rest); T={p:(2 if k<len(Xi) else 1) for k,p in enumerate(LR_)}
        LB,_=peel(Mi,[y]+Xi+rest); WB={p:(3 if k==0 else 2 if k<=len(Xi) else 1) for k,p in enumerate(LB)}
        tx=LR_[0]; wc=word_cells(T); q0=unmatched(T,1)[0][-1]
        con = LB[0]==tx
        t='c' if con else 'u'; st[t+' n']+=1
        pred=f(f(T,1),2)
        st[t+' C1 WB==f2f1T']+= pred==WB
        st[t+' C2 q0 before tau_x']+= wc.index(q0)<wc.index(tx)
        # lesions
        u1=unmatched(T,1)[0]; L1=dict(T); L1[u1[0]]=2; L1=f(L1,2)
        inform = u1[0]!=u1[-1]
        if inform: st[t+' L1 informative']+=1; st[t+' L1 leftmost-unmatched passes']+= L1==WB
        L2=dict(T); L2[tx]=3
        st[t+' L2 tau_x->3 only passes']+= L2==WB
for k in sorted(st): print(k,st[k])
