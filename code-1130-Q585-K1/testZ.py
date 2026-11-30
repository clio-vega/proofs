"""Semistandard (horizontal-strip-stage) version of Conjecture D, and the crystal-commutation form.
For SSYT R on alpha (entries <= l(alpha)), migrate nest A in strip_order(R); Z_R = landed cells carrying R's labels.
(T1) Z_R semistandard; rect(std Z_R) = std R.  (T2) Z_{f_i R} = f_i Z_R.  (T3) same mosaic (tiling) after the {i,i+1} block."""
from common import *
from sw import *
from crys import *
import sys
from collections import Counter
maxs=int(sys.argv[1]); st=Counter()
def stdz(T):
    keys=sorted(T,key=lambda x:(T[x],x[0])); return {x:k+1 for k,x in enumerate(keys)}
def is_ssyt(T):
    return all(((c+1,r) not in T or T[(c+1,r)]>=v) and ((c,r+1) not in T or T[(c,r+1)]>v) for (c,r),v in T.items())
def tiling(b): return frozenset((k,frozenset(vs)) for k,vs in b.tiles.values())
for lam,mu,nt,T,c in census(maxs):
    b=mosaic_of(T,nt); A=set(b.nest[0]['pos']); l=len(lam)
    _,Rii=readout(b,0,1,'N')
    Z={}
    for R in ssyt(A,l):
        w=strip_order(R); boxes,_=peel(b,w)
        Zr={bx:R[x] for bx,x in zip(boxes,w)}; Z[tuple(sorted(R.items()))]=Zr
        st['R']+=1; st['T1 ssyt']+=is_ssyt(Zr)
        Rs,_=rect(stdz(Zr)); st['T1 rect(std Z)=std R']+= Rs==stdz(R)
        if all(v==r+1 for (cc,r),v in R.items()): st['hw: Z=Tao']+= norm(Zr)==norm(Rii)
    for key,Zr in Z.items():
        R=dict(key)
        for i in range(1,l):
            R2=f(R,i)
            if R2 is None: continue
            st['f pairs']+=1; Z2=Z[tuple(sorted(R2.items()))]
            fz=f(Zr,i); st['T2 Z(f R)=f Z(R)']+= (fz is not None and fz==Z2)
            # T3: tiling after the block of labels >= i
            w1=strip_order(R); w2=strip_order(R2)
            n1=sum(1 for v in R.values() if v>=i); n2=sum(1 for v in R2.values() if v>=i)
            assert n1==n2
            _,b1=peel(b,w1[:n1]); _,b2=peel(b,w2[:n2])
            st['T3 same tiling after block']+= tiling(b1)==tiling(b2)
    st['mosaics']+=1
print(dict(st))
