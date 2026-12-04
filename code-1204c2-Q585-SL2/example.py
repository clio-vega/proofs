"""Smallest 3-row-nest board: print alpha, G=std g, and for u_alpha, lw_alpha and one f_i pair: Z(R) and j_G(R)+t."""
import sys
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0,'/home/clio/projects/proofs/code-1202c2-Q585-J1')
sys.argv=['x','4']
exec(open('jgen.py').read().split("st=Counter()")[0])
from crys import f
done=0
for lam,mu,nt,T,c in census(4,1):
    if len(lam)!=3: continue
    b=mosaic_of(T,nt); A=set(b.nest[0]['pos']); G=stdz(g_of(b))
    print('lam,mu,nu=',lam,mu,nt,' alpha cells (col,row)=',sorted(A)); print(' G=',sorted(G.items()))
    for R in ssyt(A,3):
        w=strip_order(R); boxes,_=peel(b,w); Z={bx:R[x] for bx,x in zip(boxes,w)}
        V=J(G,w,R); t=fit(Z,V)
        print('  R=',sorted(R.items()),' order',w,'\n    Z=',sorted(Z.items()),' jG(R)=',sorted(V.items()),' t=',t)
    done+=1
    if done==1: break
