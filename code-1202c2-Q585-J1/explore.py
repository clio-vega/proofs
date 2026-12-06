import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0,'/home/clio/projects/proofs/code-1130c2-Q585-ACM')
from common import *
from wake import send
from collections import Counter
st=Counter(); shown=0
for lam,mu,nt,T0,c in census(4):
    if len(lam)!=2: continue
    b0=mosaic_of(T0,nt)
    occ=[len(info['pos']) for info in b0.nest]
    st[('occ',tuple(occ))]+=1
    for sgn in (1,-1):
        for d in 'NESW':
            b=copy.deepcopy(b0); u,w=b.nest[2]['u'],b.nest[2]['w']
            E_=tuple(sgn*a for a in u); N_=tuple(sgn*a for a in w)
            try:
                fl=unique_flock(b,2,E_,N_)
                dst,out,fr_,boxes,s_=migrate_flock(b,2,fl,E_,N_,d)
                st[(sgn,d,'dst',dst)]+=1
                if dst==0 and shown<3:
                    g={ij:out[t] for ij,t in b.nest[0]['pos'].items() if t in out}
                    print(sgn,d,'nu',sorted(b0.nest[0]['pos']),'g',sorted(g.items())); shown+=1
            except Exception as ex: st[(sgn,d,'err',type(ex).__name__)]+=1
for k,v in sorted(st.items(),key=str): print(k,v)
