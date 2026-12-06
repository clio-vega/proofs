import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0,'/home/clio/projects/proofs/code-1130c2-Q585-ACM')
from common import *
from crys import word_cells
from wake import send
from solo import boxes
from collections import Counter
def unmatched(T, ignore=()):
    stack=0; un=[]
    for c in word_cells(T):
        if c in ignore: continue
        if T[c]==2: stack+=1
        else:
            if stack: stack-=1
            else: un.append(c)
    return un
st=Counter(); N=int(sys.argv[1]); mn=int(sys.argv[2]) if len(sys.argv)>2 else 1
for lam,mu,nt,T,c in census(N,mn):
    if len(lam)!=2: continue
    b0=mosaic_of(T,nt); A=sorted(b0.nest[0]['pos'])
    a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
    if bb==0 or a==bb: continue
    X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0]); y=(a-1,0)
    for i in range(1,bb+1):
        Mi=copy.deepcopy(b0)
        for x in X[:i-1]: send(Mi,x)
        Xi=X[i-1:]; rest=[(c_,0) for c_ in range(a-2,-1,-1)]
        L,_=peel(Mi,Xi+[y]+rest)
        Tb={**{p:2 for p in L[:len(Xi)]},**{p:1 for p in L[len(Xi):]}}
        tx=L[0]; q1=unmatched(Tb,{tx})[-1]
        by=copy.deepcopy(Mi); ty=boxes(by,[send(by,y)])[0]
        if ty!=tx: continue
        st['c']+=1
        if len(Xi)<2: st['b=1']+=1; continue
        d2=L[1]
        st['bracket: last unm ignoring tx,d2 == q1']+= unmatched(Tb,{tx,d2})[-1]==q1
        bx=copy.deepcopy(Mi); send(bx,Xi[0])
        b1=copy.deepcopy(bx); tyx=boxes(b1,[send(b1,y)])[0]
        b2=copy.deepcopy(bx); tx2=boxes(b2,[send(b2,Xi[1])])[0]
        st['b>=2']+=1; st['tau_y(M_x)==q1']+= tyx==q1; st['uncontested at M_x']+= tyx!=tx2; st['tau_x2(M_x)==d2']+=tx2==d2
print(dict(st))
