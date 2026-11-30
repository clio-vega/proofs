import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1')
from common import *
from crys import unmatched, f as f_op
from collections import Counter
def tiling(b): return frozenset((k,frozenset(vs)) for k,vs in b.tiles.values())
def peel_trace(board, order, cut):
    """peel, also return tiling after the first `cut` rhombi"""
    b=copy.deepcopy(board); info=b.nest[0]; u,w=info['u'],info['w']; d=unit_dir(w)
    landed=[]; dst=None; snap=None
    for n,ij in enumerate(order):
        if n==cut: snap=tiling(b)
        t=info['pos'].pop(ij); R,X,ij2,st_=b.journey(t,0,d); dst=X; landed.append(R)
    if cut==len(order): snap=tiling(b)
    E2,N2,ang=induced(b,dst,u,w)
    return [box_of(b,dst,b.tiles[R][1],E2,N2) for R in landed], snap
st=Counter(); bad=[]
N=int(sys.argv[1]); mn=int(sys.argv[2]) if len(sys.argv)>2 else 1
for lam,mu,nt,T,c in census(N,mn):
    if len(lam)!=2: continue
    b_=mosaic_of(T,nt); A=sorted(b_.nest[0]['pos'])
    a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
    X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0])
    W=sorted([x for x in A if x[1]==0 and x[0]<bb],key=lambda x:-x[0])
    for k in range(1,a-bb+1):
        Yhi=[(c,0) for c in range(a-1,bb+k-1,-1)]; y=(bb+k-1,0); Ylo=[(c,0) for c in range(bb+k-2,bb-1,-1)]
        o1=Yhi+X+[y]+Ylo+W; o2=Yhi+[y]+X+Ylo+W; cut=len(Yhi)+len(X)+1
        L1,t1=peel_trace(b_,o1,cut); L2,t2=peel_trace(b_,o2,cut)
        lab1={o1[n]:L1[n] for n in range(len(o1))}; lab2={o2[n]:L2[n] for n in range(len(o2))}
        Rk={x:(2 if (x in X or x in Yhi) else 1) for x in A}; Rk1=dict(Rk); Rk1[y]=2
        Zk={lab1[x]:Rk[x] for x in A}; Zk1={lab2[x]:Rk1[x] for x in A}
        fz=f_op(Zk,1)
        st['steps']+=1; st['Z(fR)=fZ(R)']+= fz==Zk1
        st['Q1 tiling eq after {X,y}']+= t1==t2
        S1={lab1[x] for x in X+[y]}; S2={lab2[x] for x in X+[y]}
        st['Q2 land(X∪y) eq']+= S1==S2
        st['Q3 later landings eq']+= all(lab1[x]==lab2[x] for x in Ylo+W)
        ui,uj=unmatched(Zk,1)
        st['Q4 land_k(y)=rightmost unmatched 1']+= bool(ui) and lab1[y]==ui[-1]
        st['Q2&Q3']+= S1==S2 and all(lab1[x]==lab2[x] for x in Ylo+W)
        st['b=1 steps']+= bb==1
        if not(S1==S2) and len(bad)<4: bad.append((lam,mu,nt,k))
print(dict(st)); print(bad)
