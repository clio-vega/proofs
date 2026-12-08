"""Step 5: in the engine's conventions, is  is_lr(T)  <=>  rect(T) = Can(content(T))  ?
Classical (Fulton, Young Tableaux ch.5), but is_lr's word convention is the engine's own,
so check the biconditional on random skew semistandard tableaux rather than assume it."""
import sys, random, itertools
sys.path.insert(0,'/home/clio/projects/proofs/code-1207-Q602b')
from collections import Counter
from eng import semistd, rectify, can_tab, content_of, corners, shape_of
sys.path.insert(0,'/home/clio/projects/proofs/code-1112c2-Q585')
from flock import is_lr

def skews(maxout=7, maxrow=4, maxval=4):
    """all (inner nu, outer theta, filling) with theta/nu skew semistandard, small."""
    def parts(n, r):
        if r==0: return [()] if n==0 else []
        out=[]
        for a in range(n,0,-1):
            for rest in parts(n-a, r-1):
                if not rest or rest[0]<=a: out.append((a,)+rest)
        return out
    for so in range(1, maxout+1):
        for th in parts(so, maxrow):
            cells=[(i,j) for j,L in enumerate(th) for i in range(L)]
            for si in range(0, so):
                for nu in ([()] if si==0 else parts(si, maxrow)):
                    nus={(i,j) for j,L in enumerate(nu) for i in range(L)}
                    if not nus <= set(cells): continue
                    sk=[c for c in cells if c not in nus]
                    if not sk or len(sk)>6: continue
                    for vals in itertools.product(range(1,maxval+1), repeat=len(sk)):
                        T=dict(zip(sk,vals))
                        if not semistd(T): continue
                        yield nu, nus, T

n=0; agree=0; lr=0; both=Counter()
for nu, nus, T in skews():
    n+=1
    L=is_lr(T)
    R=(rectify(T, nus)==can_tab(tuple(content_of(T))))
    both[(L,R)]+=1
    agree+= (L==R); lr+=L
print("skew semistandard tableaux tested:", n)
print("  is_lr == (rect = Can(content)) :", agree, "/", n)
for k in sorted(both,key=lambda x:(not x[0],not x[1])): print("    is_lr=%-5s rect=Can=%-5s : %d"%(k[0],k[1],both[k]))
