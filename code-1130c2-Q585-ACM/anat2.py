"""Two-row alpha anatomy of runs A (X Ysg W) and B (Ysg X W). See PREDICTION.md."""
import sys
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1')
from common import *
from crys import word_cells, f as f_op, unmatched
from collections import Counter
st=Counter(); ex=[]
N=int(sys.argv[1])
for lam,mu,nt,T,c in census(N):
    if len(lam)!=2: continue
    b_=mosaic_of(T,nt); A=sorted(b_.nest[0]['pos'])
    a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
    X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0])
    Ys=sorted([x for x in A if x[1]==0 and x[0]>=bb],key=lambda x:-x[0])
    W=sorted([x for x in A if x[1]==0 and x[0]<bb],key=lambda x:-x[0])
    LA,_=peel(b_,X+Ys+W); LB,_=peel(b_,Ys+X+W)
    nx,ny=len(X),len(Ys)
    xA,yA,wA=set(LA[:nx]),set(LA[nx:nx+ny]),set(LA[nx+ny:])
    yB,xB,wB=set(LB[:ny]),set(LB[ny:ny+nx]),set(LB[ny+nx:])
    Tt={**{p:2 for p in xA},**{p:1 for p in yA|wA}}
    Yt={**{p:2 for p in xB|yB},**{p:1 for p in wB}}
    # s1 T: flip unmatched 1's
    ui,uj=unmatched(Tt,1); s1T=dict(Tt)
    for p in ui: s1T[p]=2
    st['n']+=1; st['K1 (Y==s1 T)']+= Yt==s1T
    st['P1 xA|yA==xB|yB']+= (xA|yA)==(xB|yB)
    st['P2 wB<=yA|wA']+= wB<=(yA|wA)
    st['P3 yA==yB']+= yA==yB
    st['P4 xA<=xB|yB']+= xA<=(xB|yB)
    st['xA==xB']+= xA==xB
    st['wA==wB']+= wA==wB
    st['Y empty']+= not Ys
    if len(ex)<6 and (xA|yA)!=(xB|yB): ex.append((lam,mu,nt,sorted(xA),sorted(yA),sorted(wA),sorted(xB),sorted(yB),sorted(wB)))
print(dict(st))
for e in ex: print(e)
