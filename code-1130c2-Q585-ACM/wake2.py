import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1')
from common import *
from wake import send, tiling
from collections import Counter
st=Counter(); ex=[]
N=int(sys.argv[1]); MN=int(sys.argv[2]) if len(sys.argv)>2 else 1
def boxes(b, Rs):
    info=b.nest[0]; E2,N2,ang=induced(b,1,info['u'],info['w'])
    return [box_of(b,1,b.tiles[R][1],E2,N2) for R in Rs]
for lam,mu,nt,T,c in census(N,MN):
    if len(lam)!=2: continue
    b0=mosaic_of(T,nt); A=sorted(b0.nest[0]['pos'])
    a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
    if bb==0 or a==bb: continue
    X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0]); y=(a-1,0)
    rest=[(c,0) for c in range(a-2,-1,-1)]
    for i in range(1,bb+1):
        G={}
        for ii in (i-1,i):
            L,_=peel(b0,X[:ii]+[y]+X[ii:]+rest); G[ii]=set(L[:bb+1])
        qm=G[i-1]!=G[i]
        Mi=copy.deepcopy(b0)
        for x in X[:i-1]: send(Mi,x)
        wx=set(); wy=set()
        bx=copy.deepcopy(Mi); send(bx,X[i-1],wx)
        by=copy.deepcopy(Mi); send(by,y,wy)
        inter=bool(wx&wy)
        b1=copy.deepcopy(Mi); r1=send(b1,X[i-1]); r2=send(b1,y); P1=boxes(b1,[r1,r2])
        b2=copy.deepcopy(Mi); s1=send(b2,y); s2=send(b2,X[i-1]); P2=boxes(b2,[s2,s1])  # (x,y) order
        st['n']+=1; st['intersect']+=inter; st['q moves']+=qm
        st['QM => intersect']+= (not qm) or inter
        st['QM <=> intersect']+= qm==inter
        if inter:
            st['I: pair same cell set']+= set(P1)==set(P2)
            st['I: pair same cells same identities']+= P1==P2
            st['I: x lands same']+= P1[0]==P2[0]
            st['I: y lands same']+= P1[1]==P2[1]
            st['I&QM']+=qm
            st['I&QM pair same set']+= qm and set(P1)==set(P2)
            st['I&~QM pair same set']+= (not qm) and set(P1)==set(P2)
print(dict(st))
