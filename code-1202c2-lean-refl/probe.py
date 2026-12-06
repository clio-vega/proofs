"""LEAN 12-02 c2 fidelity probe: engine nest frames (u,w) as angles, and the reflection L of refl.py."""
import sys, math, cmath
sys.path.insert(0,'/home/clio/projects/proofs/code-1202c2-Q585-J1')
sys.argv=[sys.argv[0],'3']
import importlib.util
src=open('/home/clio/projects/proofs/code-1202c2-Q585-J1/refl.py').read().split('import random; random.seed(7)')[0]
exec(src)
from mosaic import Geo
from collections import Counter
seen=Counter()
def ang(z): return round(math.degrees(cmath.phase(z)))%360
for lam,mu,nt,T0,cc in census(4):
    b=mosaic_of(T0,nt)
    for sign in (1,-1):
        g=Geo(sign)
        try: g.phi
        except: pass
    import migrate as MG; g=MG.G
    fr=tuple((ang(g.phi(b.nest[s]['u'])),ang(g.phi(b.nest[s]['w']))) for s in range(3))
    T,L=find_T(b)
    # reflection line: fixed direction of L on the plane
    v=b.nest[0]['u']; Lv=L(v)
    line=((ang(g.phi(v))+ang(g.phi(Lv)))/2)%180
    # X positions: is X_A at the hexagon? record turn order A->B->C
    XA,XB,XC=(g.phi(b.nest[s]['X']) for s in range(3))
    orient=round(math.degrees(cmath.phase((XC-XB)/(XA-XB))))
    key=(fr,line, "migrate.G", orient)
    seen[key]+=1
for k,v in seen.items(): print(v,k)
import numpy as np
print('--- side lengths: X_A + a w_A - b u_B = X_B etc.')
res=Counter()
for lam,mu,nt,T0,cc in census(4):
    b=mosaic_of(T0,nt); k0=max(nt[0],1)+1; k1=len(nt)+1
    N=b.nest; out=[]
    for s in range(3):
        t=(s+1)%3
        M=np.array([N[s]['w'],[-x for x in N[t]['u']]],dtype=float).T
        rhs=np.array([x-y for x,y in zip(N[t]['X'],N[s]['X'])],dtype=float)
        sol,*_=np.linalg.lstsq(M,rhs,rcond=None)
        ok=np.allclose(M@sol,rhs); out.append((tuple(int(round(v)) for v in sol),ok))
    res[((k0,k1),tuple(out))]+=1
for k,v in sorted(res.items()): print(v,k)
