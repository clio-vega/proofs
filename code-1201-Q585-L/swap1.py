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
        if T[c]==2:
            if c not in ignore: stack+=1
        else:
            if stack: stack-=1
            else: un.append(c)
    return un
def tiles_of(b): return sorted((k, tuple(sorted(vs))) for k, vs in b.tiles.values())
st=Counter(); ex=[]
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
        Xi=X[i-1:]; rest=[(c_,0) for c_ in range(a-2,-1,-1)]
        L,_=peel(Mi,Xi+rest+[y] if False else Xi+[y]+rest)   # R_ii(Mi): X then row 0 east->west (y first of row 0)
        Tb={**{p:2 for p in L[:len(Xi)]},**{p:1 for p in L[len(Xi):]}}
        tx=L[0]
        U1=unmatched(Tb,{tx}); U0=unmatched(Tb); q1=U1[-1]; q0=U0[-1]
        by=copy.deepcopy(Mi); ry=send(by,y); ty=boxes(by,[ry])[0]
        bx=copy.deepcopy(Mi); rx=send(bx,Xi[0]); assert boxes(bx,[rx])[0]==tx
        b1=copy.deepcopy(Mi); send(b1,Xi[0]); send(b1,y)
        b2=copy.deepcopy(Mi); send(b2,y); send(b2,Xi[0])
        same=tiles_of(b1)==tiles_of(b2)
        st['n']+=1
        st['P1 ty in {tx,q1}']+= ty in (tx,q1)
        st['P2 (ty==tx) <=> q0!=q1']+= (ty==tx)==(q0!=q1)
        st['contest']+= ty==tx
        st['D ty in {tx,q0}']+= ty in (tx,q0)
        if ty!=tx:
            st['nc']+=1; st['P3 nc: ty==q1']+= ty==q1; st['P4 nc: same board']+= same
            st['nc: ty==q0']+=ty==q0
            st['L1 nc: ty==leftmost unmatched']+= ty==U0[0]
            st['nc: >=2 unmatched']+= len(U0)>=2
        else:
            st['c: same board']+=same
print(dict(st))
