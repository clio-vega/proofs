"""Adjacent swap in the peeling order: w and w' differ by transposing positions k,k+1 (incomparable cells).
(i) same tiling after both? (ii) same landing set? (iii) landing swapped (x lands where y did)?"""
from common import *
from sw import *
import sys
from collections import Counter
maxs=int(sys.argv[1]); st=Counter()
def tiling(b):
    return frozenset((k,frozenset(vs)) for k,vs in b.tiles.values())
for lam,mu,nt,T,c in census(maxs):
    b=mosaic_of(T,nt); A=set(b.nest[0]['pos'])
    for Q in lin_ext(A):
        w=Q[::-1]
        for k in range(len(w)-1):
            x,y=w[k],w[k+1]
            if x[0]<=y[0] and x[1]<=y[1] or y[0]<=x[0] and y[1]<=x[1]: continue
            w2=w[:k]+[y,x]+w[k+2:]
            # only canonical representative: Q increasing lexicographic to avoid double count
            if w2<w: continue
            bx,b1=peel(b,w[:k+2]); by,b2=peel(b,w2[:k+2])
            st['pairs']+=1
            st['same tiling']+= tiling(b1)==tiling(b2)
            st['same landing set']+= {bx[k],bx[k+1]}=={by[k],by[k+1]}
            st['earlier landings equal']+= bx[:k]==by[:k]
            st['x lands same cell']+= bx[k]==by[k+1]
            st['positions identical (x first lands where y first lands)']+= bx[k]==by[k]
print(dict(st))
