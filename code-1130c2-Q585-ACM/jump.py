import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1')
from common import *
from wake import send
from solo import boxes
from collections import Counter
st=Counter()
N=int(sys.argv[1])
for lam,mu,nt,T,c in census(N):
    if len(lam)!=2: continue
    b0=mosaic_of(T,nt); A=sorted(b0.nest[0]['pos'])
    a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
    if bb==0 or a==bb: continue
    X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0]); y=(a-1,0)
    rest=[(c,0) for c in range(a-2,-1,-1)]
    LA,_=peel(b0,X+[y]+rest); xA=set(LA[:bb])
    q={}
    for ii in range(bb+1):
        L,_=peel(b0,X[:ii]+[y]+X[ii:]+rest); q[ii]=(set(L[:bb+1])-xA).pop()
    for i in range(1,bb+1):
        Mi=copy.deepcopy(b0)
        for x in X[:i-1]: send(Mi,x)
        bx=copy.deepcopy(Mi); tx=boxes(bx,[send(bx,X[i-1])])[0]
        by=copy.deepcopy(Mi); ty=boxes(by,[send(by,y)])[0]
        if tx!=ty: continue
        b1=copy.deepcopy(Mi); r1=send(b1,X[i-1]); r2=send(b1,y); P1=boxes(b1,[r1,r2])
        b2=copy.deepcopy(Mi); s1=send(b2,y); s2=send(b2,X[i-1]); P2=boxes(b2,[s1,s2])
        st['contests']+=1
        st['J1 displaced x_i -> q_{i-1}']+= P2[1]==q[i-1]
        st['J2 displaced y -> q_i']+= P1[1]==q[i]
        st['b=1 contests']+= bb==1
print(dict(st))
