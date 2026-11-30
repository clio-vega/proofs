"""Conjecture D: for EVERY peeling order w of nest A (reverse of an SYT Q of alpha), S_w := reverse-landing numbering of the
landed cells (+ induced frame) is standard, rect(S_w) = Q, and all S_w are dual equivalent (same shape evolution).
Plus (a): std(Tao) = S_{w_+}."""
from common import *
from sw import *
import sys, time
maxs=int(sys.argv[1]); st={}; t0=time.time()
def bump(k,c=True): st[k]=st.get(k,0)+bool(c)
def stdz(T):  # standard order: smaller value, then west
    keys=sorted(T,key=lambda x:(T[x],x[0])); return {x:k+1 for k,x in enumerate(keys)}
for lam,mu,nt,T,c in census(maxs):
    b=mosaic_of(T,nt); A=set(b.nest[0]['pos'])
    _,Rii=readout(b,0,1,'N'); _,Kap=readout(b,0,-1,'S'); l=len(lam)
    colh={i:sum(1 for (a,bb) in A if a==i) for (i,j) in A}
    wminus=sorted(A,key=lambda x:(colh[x[0]]-x[1],-x[0]-1))
    evs=set(); allok=True
    for Q in lin_ext(A):
        n=len(Q); w=Q[::-1]
        boxes,_=peel(b,w)
        S={x:n-k for k,x in enumerate(boxes)}  # last landed gets 1
        ok_std=is_std(S); bump('S_w standard',ok_std); bump('orders')
        R,ev=rect(S); Qd={x:k+1 for k,x in enumerate(Q)}; Qt={(r,c):v for (c,r),v in Qd.items()}; bump("rect=Q^t",R==Qt)
        bump('rect(S_w)=Q', R==Qd); evs.add(ev)
        R2,ev2=rect(S,'col'); evs.add(('col',ev2))
        if w==wminus: bump('kappa order found'); bump("(a') std(revrot kappa)=S_-", norm(stdz(revrot(Kap,l)))==norm(S))
        if w==sorted(A,key=lambda x:(x[1],x[0]),reverse=True):  # Tao order
            bump('Tao order found'); bump('(a) std(Tao)=S_+', stdz(Rii)==S)
    bump('mosaics'); bump('D: one shape evolution', len(evs)==2)
print(st,'%.0fs'%(time.time()-t0))
