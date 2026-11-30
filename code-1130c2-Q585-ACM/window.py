import sys
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1')
from common import *
from sw import lin_ext
from collections import Counter
st=Counter(); shapes=Counter(); ex=[]
N=int(sys.argv[1])
for lam,mu,nt,T,c in census(N):
    b=mosaic_of(T,nt); A=set(b.nest[0]['pos'])
    seen={}
    exts=list(lin_ext(A))
    extset={tuple(Q) for Q in exts}
    for Q in exts:
        w=tuple(Q[::-1])
        if w not in seen: seen[w]=peel(b,list(w))[0]
    for w,L in seen.items():
        n=len(w)
        for k in range(n-1):
            w2=w[:k]+(w[k+1],w[k])+w[k+2:]
            if w2 not in seen or w2<w: continue
            L2=seen[w2]; D=[t for t in range(n) if L[t]!=L2[t]]
            st['swaps']+=1
            rel=tuple(t-k for t in D); shapes[rel]+=1
            st['WIN D⊆{k,k+1,k+2}']+= set(rel)<= {0,1,2}
            st['WIN2 D⊆{k-1..k+2}']+= set(rel)<= {-1,0,1,2}
            st['SWAP2 consecutive transposition']+= len(D)==2 and D[1]==D[0]+1 and L[D[0]]==L2[D[1]] and L[D[1]]==L2[D[0]]
            st['same cell set overall']+= set(L)==set(L2)
            st['D empty']+= not D
            if len(ex)<4 and not set(rel)<={-1,0,1,2}: ex.append((lam,mu,nt,w,k,D))
print(dict(st)); print(shapes.most_common(15)); print(ex)
