"""Exact (un-normalised) identification: g(Q) at Q's nest-A packed positions == kappa(P) in readout box coords,
and kappa(P) union nest-B positions of P is a straight shape with nest B = mu at standard position."""
import sys
from rot import *
st=Counter()
for lam,mu,nt,T,c in census(int(sys.argv[1])):
    P=mosaic_of(T,nt); _,K=readout(P,0,-1,'S'); Q,_=rotate(P,1); gQ=g_of(Q)
    st['n']+=1; st['g(Q)==kappa(P) exactly']+= gQ==K
    Bpos=set(P.nest[1]['pos']); st['nest B of P == mu cells']+= Bpos==set(u_of(mu))
    st['kappa(P) == T exactly (T on nu/mu, (c,r))']+= K==T
print(dict(st))
