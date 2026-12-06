"""How often does the chain use each transposition type (MC non-adjacent / SW column (up) / SW row (right))?"""
import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0,'/home/clio/projects/proofs/code-1130c2-Q585-ACM')
from common import *
from wake import send
from helpers import syts, g_of
from collections import Counter
def stdz(g):
    o=sorted(g,key=lambda c:(g[c],c[0])); return {c:k+1 for k,c in enumerate(o)}
st=Counter()
for lam,mu,nt,T0,cc in census(int(sys.argv[1])):
    if len(lam)!=2: continue
    b0=mosaic_of(T0,nt); A=sorted(b0.nest[0]['pos'])
    a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
    if bb==0 or a==bb: continue
    G=stdz(g_of(b0)); nu=set(A)
    for c in [cc_ for cc_ in nu if (cc_[0]+1,cc_[1]) not in nu and (cc_[0],cc_[1]+1) not in nu]:
        h=c
        for d in sorted(G,key=lambda x:G[x]):     # process increasing standard order
            if d==(h[0],h[1]+1): st['SW column (d=h+up)']+=1; h=d
            elif d==(h[0]+1,h[1]): st['SW row (d=h+right)']+=1; h=d
            else: st['MC (non-adjacent)']+=1
print(dict(st))
