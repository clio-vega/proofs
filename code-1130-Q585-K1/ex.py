from common import *
from sw import *
n_=0
for lam,mu,nt,T,c in census(4):
    b=mosaic_of(T,nt); A=set(b.nest[0]['pos'])
    if len(A)<3: continue
    print('lam',lam,'mu',mu,'nu',nt,'A cells',sorted(A),'B nest',sorted(b.nest[1]['pos']))
    for Q in lin_ext(A):
        w=Q[::-1]; boxes,_=peel(b,w); n=len(w)
        S={x:n-k for k,x in enumerate(boxes)}; R,ev=rect(S)
        print('  Q',Q,' S',sorted(S.items()),' rect',sorted(R.items()),'ev',ev)
    n_+=1
    if n_>=2: break
