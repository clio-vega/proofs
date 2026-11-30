"""Out-of-sample K1 on census6 (max(|lam|,|mu|)=6). PREDICTION written 2026-11-30 before running: K1 449/449.
Controls (each lands in LR but should be wrong): C1 hw(rot(Tao)) values kept; C2 hw(revrot(kappa)) == kappa (is K the
identity on kappa?); C3 hw(revrot(Tao)) vs a different LR element of the same cell."""
from common import *
import time
def rot(T): return {(-c,-r):v for (c,r),v in T.items()}
st={}; t0=time.time()
def bump(k,c=True): st[k]=st.get(k,0)+bool(c)
cellbuf={}
for lam,mu,nt,T,c in census(6,6):
    b=mosaic_of(T,nt)
    _,Rii=readout(b,0,1,'N'); _,K=readout(b,0,-1,'S')
    l=len(lam); h=norm(hw(revrot(Rii,l)))
    bump('n'); bump('kappa=T',norm(K)==norm(T)); bump('K1',h==norm(T))
    bump('C1 hw(rot Tao)=T',norm(hw(rot(Rii)))==norm(T))
    bump('C2 hw(revrot T)=T',norm(hw(revrot(T,l)))==norm(T))
    cellbuf.setdefault((lam,mu,nt),[]).append((norm(T),h))
for key,L in cellbuf.items():
    for i,(t,h) in enumerate(L):
        bump('C3 n'); bump('C3 hw(revrot Tao_other)=T', L[(i+1)%len(L)][1]==t)
print(st,'%.0fs'%(time.time()-t0))
