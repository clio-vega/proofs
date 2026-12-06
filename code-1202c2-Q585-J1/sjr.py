"""PROVE 12-02 c2: single-journey reversibility. x (nest-A corner) -> B along w_A, landing b. From L', send b (nest-B corner)
along each candidate direction; which restore L (tiling) with landing back at x in A?"""
import sys, copy, cmath, math
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0,'/home/clio/projects/proofs/code-1130c2-Q585-ACM')
from common import *
from wake import tiling
from collections import Counter
import random; random.seed(3)
def corners(S): return [c for c in S if (c[0]+1,c[1]) not in S and (c[0],c[1]+1) not in S]
def go(b,src,ij,dvec):
    info=b.nest[src]; t=info['pos'].pop(ij); R,X,ij2,s=b.journey(t,src,unit_dir(dvec)); return X,ij2
st=Counter()
for lam,mu,nt,T0,cc in census(int(sys.argv[1])):
    b0=mosaic_of(T0,nt)
    states=[b0]
    b=copy.deepcopy(b0)
    for _ in range(3):
        cs=corners(set(b.nest[0]['pos']))
        if not cs: break
        x=random.choice(cs); go(b,0,x,b.nest[0][random.choice('uw')]); states.append(copy.deepcopy(b))
    for L in states:
        for x in corners(set(L.nest[0]['pos'])):
            L1=copy.deepcopy(L); X,bij=go(L1,0,x,L.nest[0]['w'])
            if X!=1: st['x->B did not land in B']+=1; continue
            st['n']+=1
            B=L.nest[1]; neg=lambda v: tuple(-a for a in v)
            for name,dv in (('u_B',B['u']),('-u_B',neg(B['u'])),('w_B',B['w']),('-w_B',neg(B['w'])),('-w_A (exact reverse)',neg(L.nest[0]['w']))):
                L2=copy.deepcopy(L1)
                try:
                    Y,ij=go(L2,1,bij,dv)
                    st[name+': restores L']+= (Y==0 and ij==x and tiling(L2)==tiling(L))
                except Exception as ex: st[name+': error '+type(ex).__name__]+=1
for k in sorted(st): print(k,st[k])
