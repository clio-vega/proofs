from chain import *
def show(T):
    T=norm(T); T=dict(T); rows=sorted({r for c,r in T},reverse=True); C=max(c for c,r in T)
    return ' / '.join(''.join(str(T[(c,r)]) if (c,r) in T else '.' for c in range(C+1)) for r in rows)
k=0
for lam,mu,nt,T,c in census(4):
    b_=mosaic_of(T,nt); A=set(b_.nest[0]['pos'])
    if len(A)!=3 or len(lam)!=2: continue
    l=2; R={x:x[1]+1 for x in A}; Z0=Zof(b_,R); R1=s(R,1); Z1=Zof(b_,R1)
    _,Kap=readout(b_,0,-1,'S'); _,Rii=readout(b_,0,1,'N')
    print('lam',lam,'mu',mu,'nu',nt,'alpha cells',sorted(A))
    print('  Tao=Z(u)   ',show(Z0),'| order',strip_order(R))
    print('  Y=Z(lw)    ',show(Z1),'| order',strip_order(R1))
    print('  s_1 Tao    ',show(s(Z0,1)))
    print('  kappa      ',show(Kap),' hw(revrot Tao)',show(hw(revrot(Rii,l))),' T',show(T))
    k+=1
    if k>=3: break
