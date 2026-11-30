"""Extremal chain hw=u_alpha -> lw along a reduced word of w_0 in S_l (s_i = string reflection).
At each step R -> s_i R (R's i-block is hw of its i-string): check
 (E) Z(s_i R) = s_i Z(R);  (L1) mosaic after the block of labels >= i identical;  (SL2-ends) Z(R)'s i-block hw, Z(s_i R)'s lw.
Control (lesion): within each label process WEST->EAST instead of east->west: does (E) still hold?"""
from common import *
from sw import *
from crys import *
import sys
from collections import Counter
st=Counter()
maxs=int(sys.argv[1]) if len(sys.argv)>1 else 4
def tiling(b): return frozenset((k,frozenset(vs)) for k,vs in b.tiles.values())
def s(T,i):
    ui,uj=unmatched(T,i); d=len(ui)-len(uj)
    for _ in range(abs(d)): T=f(T,i) if d>0 else e(T,i)
    return T
def w0_word(l):  # reduced word of w0 in S_l: (1)(2 1)(3 2 1)...
    return [j for k in range(1,l) for j in range(k,0,-1)]
def Zof(b,R,lesion=False):
    w=sorted(R,key=lambda x:(-R[x],x[0])) if lesion else strip_order(R)
    try: boxes,_=peel(b,w)
    except Exception as ex: return None
    return {bx:R[x] for bx,x in zip(boxes,w)}
def main():
  pass
if __name__=="__main__":
 for lam,mu,nt,T,c in census(maxs):
     b=mosaic_of(T,nt); A=set(b.nest[0]['pos']); l=len(lam)
     R={x:x[1]+1 for x in A}; Z=Zof(b,R); ZL=Zof(b,R,True); okE=True; okL=True
     for i in reversed(w0_word(l)):  # apply s_{iN} first
         R2=s(R,i); Z2=Zof(b,R2); st['steps']+=1
         e_ok = Z2==s(Z,i); st['E']+=e_ok; okE&=e_ok
         st['SL2 ends: Z(R) i-hw']+= not unmatched(Z,i)[1]; st['SL2 ends: Z(s R) i-lw']+= not unmatched(Z2,i)[0]
         n1=sum(1 for v in R.values() if v>=i); _,b1=peel(b,strip_order(R)[:n1]); _,b2=peel(b,strip_order(R2)[:n1])
         st['L1']+= tiling(b1)==tiling(b2)
         ZL2=Zof(b,R2,True)
         if ZL is None or ZL2 is None: st['lesion stuck']+=1; okL=False
         else:
             le = ZL2==s(ZL,i); st['lesion E']+=le; okL&=le
             ZL=ZL2
         R,Z=R2,Z2
     _,Kap=readout(b,0,-1,'S'); st['chain end = revrot(kappa)']+= norm(Z)==norm(revrot(Kap,l))
     st['mosaics']+=1; st['mosaics all E']+=okE; st['mosaics lesion all E']+=okL
 print(dict(st))
