"""PROVE 12-02 c1. Strong test of [J_A]: for EVERY SYT P of the remaining nest shape nu (send cells in decreasing P),
the landing SYT S_P on Sigma (frame of crys.py: R=r, C=c, increasing in both) satisfies
  (R1) S_P is standard;  (R2) jdt-rectification of S_P (own implementation, row-major inner corners) == P  (nest (i,j)->(R=j,C=i));
  (R3) shape evolution under that rectification is the same for all P (partial dual-equivalence check).
Lesion: compare rect(S_P) with P transposed (must fail when nu is not symmetric)."""
import sys, copy, itertools
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0,'/home/clio/projects/proofs/code-1130c2-Q585-ACM')
from common import *
from wake import send
from collections import Counter

def syts(shape_cells):
    cells=list(shape_cells); n=len(cells); out=[]
    def rec(P,k):
        if k>n: out.append(dict(P)); return
        for c in cells:
            if c in P: continue
            i,j=c
            if (i>0 and (i-1,j) not in P) or (j>0 and (i,j-1) not in P): continue
            P[c]=k; rec(P,k+1); del P[c]
    rec({},1); return out

def jdt_rect(S):
    """S: dict (R,C)->v standard skew. Rectify by forward slides; inner corners chosen max-R then max-C. Returns (straight dict, shape seq)."""
    S=dict(S); R0=min(R for R,C in S); C0=min(C for R,C in S)
    S={(R-R0,C-C0):v for (R,C),v in S.items()}
    evo=[]
    while True:
        mu={(R,C) for R in range(0,1+max(R for R,C in S)) for C in range(0,1+max(C for R,C in S))
            if (R,C) not in S and any(R2>=R and C2>=C for (R2,C2) in S)}
        if not mu: break
        corners=[c for c in mu if (c[0]+1,c[1]) not in mu and (c[0],c[1]+1) not in mu]
        e=max(corners)
        while True:
            dn=(e[0]+1,e[1]); rt=(e[0],e[1]+1)
            cand=[x for x in (dn,rt) if x in S]
            if not cand: break
            x=min(cand,key=lambda t:S[t]); S[e]=S.pop(x); e=x
        evo.append(e)
    return S, tuple(evo)

st=Counter(); N=int(sys.argv[1]); mn=int(sys.argv[2]) if len(sys.argv)>2 else 1
for lam,mu,nt,T0,c in census(N,mn):
    if len(lam)!=2: continue
    b0=mosaic_of(T0,nt); A=sorted(b0.nest[0]['pos'])
    a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
    if bb==0 or a==bb: continue
    X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0])
    for lv in range(1,bb+1):
        Mi=copy.deepcopy(b0)
        for x in X[:lv-1]: send(Mi,x)
        nest=[(i,0) for i in range(a)]+[x for x in X[lv-1:]]
        evos=set(); st['levels']+=1
        for P in syts(nest):
            n=len(P); order=sorted(P,key=lambda c:-P[c])
            try: L,_=peel(Mi,order)
            except Exception as ex: st['engine refused order']+=1; continue
            S={p:n-k for k,p in enumerate(L)}
            st['n']+=1
            std=all(not((R,C+1) in S and S[(R,C+1)]<=v) and not((R+1,C) in S and S[(R+1,C)]<=v) for (R,C),v in S.items())
            st['R1 standard']+=std
            if not std: continue
            Q,evo=jdt_rect(S); evos.add(evo)
            # jdt_rect keys cells as given, i.e. (c,r); nest (i,j) <-> (c=i, r=j)
            target={(i,j):v for (i,j),v in P.items()}
            st['R2 rect == P (nest (i,j)->(c=i,r=j))']+= Q==target
            PR_order=[x for x in X[lv-1:]]+[(i,0) for i in range(a-1,-1,-1)]
            PR={cc:n-k for k,cc in enumerate(PR_order)}
            if P!=PR: st['lesion (P!=P_R): rect == P_R']+= Q=={(i,j):v for (i,j),v in PR.items()}; st['lesion informative']+=1
        st['R3 one shape-evolution per level']+= len(evos)==1
for k in sorted(st): print(k,st[k])
