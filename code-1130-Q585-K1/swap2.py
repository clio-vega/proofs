"""How does S_{w s_k} differ from S_w? Report the set of times whose landing cell changed, relative to k."""
from common import *
from sw import *
import sys
from collections import Counter
maxs=int(sys.argv[1]); st=Counter()
for lam,mu,nt,T,c in census(maxs):
    b=mosaic_of(T,nt); A=set(b.nest[0]['pos'])
    for Q in lin_ext(A):
        w=Q[::-1]; bx,_=peel(b,w)
        for k in range(len(w)-1):
            x,y=w[k],w[k+1]
            if x[0]<=y[0] and x[1]<=y[1] or y[0]<=x[0] and y[1]<=x[1]: continue
            w2=w[:k]+[y,x]+w[k+2:]
            if w2<w: continue
            by,_=peel(b,w2)
            diff=tuple(t-k for t in range(len(w)) if bx[t]!=by[t])
            st[diff]+=1
print(sorted(st.items(),key=lambda z:-z[1]))
