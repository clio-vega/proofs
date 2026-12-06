import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0,'/home/clio/projects/proofs/code-1130c2-Q585-ACM')
from common import *
from wake import send
from helpers import syts, fslide, g_of
from collections import Counter
def stdz(g):
    o=sorted(g,key=lambda c:(g[c],c[0])); return {c:k+1 for k,c in enumerate(o)}
st=Counter(); N=int(sys.argv[1]); mn=int(sys.argv[2]) if len(sys.argv)>2 else 1
for lam,mu,nt,T0,cc in census(N,mn):
    if len(lam)!=2: continue
    b0=mosaic_of(T0,nt); A=sorted(b0.nest[0]['pos'])
    a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
    if bb==0 or a==bb: continue
    X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0])
    for lv in range(1,bb+1):
        Mi=copy.deepcopy(b0)
        for x in X[:lv-1]: send(Mi,x)
        g0=stdz(g_of(Mi)); ts=set(); tsT=set()
        for P in syts(set(Mi.nest[0]['pos'])):
            n=len(P); order=sorted(P,key=lambda c:-P[c])
            L,_=peel(Mi,order); S={p:n-k for k,p in enumerate(L)}
            g=dict(g0); V={}
            for c in order:
                g,e=fslide(g,c); V[e]=P[c]
            inv={v:c for c,v in V.items()}; invS={v:c for c,v in S.items()}
            t={(invS[v][0]-inv[v][0],invS[v][1]-inv[v][1]) for v in inv}
            tT={(invS[v][0]-inv[v][1],invS[v][1]-inv[v][0]) for v in inv}
            st['orders']+=1; st['S_P = V_P + t (single t)']+= len(t)==1
            st['lesion transpose']+= len(tT)==1
            if len(t)==1: ts|=t
        st['levels']+=1; st['one t per level']+= len(ts)==1
for k in sorted(st): print(k,st[k])
