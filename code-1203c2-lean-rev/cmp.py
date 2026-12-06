import sys, runpy
sys.path.insert(0,'/home/clio/projects/proofs/code-1120-Q597')
import localenum as LE
H = runpy.run_path('/home/clio/projects/proofs/code-1127c2-Q597/hexenum.py', run_name='hexenum')
hx=set()
for cl in H['frontier']:
    if sorted(H['kind'](c) for c in cl) != ['rh','sq','tri','tri']: continue
    hx.add(frozenset(frozenset(tuple(P) for P in t) for t in cl))
print(len(hx))
le=set(); lu={}
for u in LE.UNITS:
    R,Hs=LE.classify('B',u)
    for typ,Hh in Hs:
        k=frozenset(t[1] for t in Hh); le.add(k); lu[k]=(u,typ)
print(len(le), len(le&hx), len(le-hx), len(hx-le))
from fractions import Fraction as Fr
ex=set()
for cl in H['frontier']:
    if sorted(H['kind'](c) for c in cl) != ['rh','sq','tri','tri']: continue
    bd = H['boundary'](cl); cyc = H['cycle_of'](bd)
    if cyc is None: continue
    zz = [H['ph'](P) for P in cyc]; m = len(zz)
    corners = [cyc[i] for i in range(m) if abs(((zz[i]-zz[i-1]).conjugate()*(zz[(i+1)%m]-zz[i])).imag) > 1e-9]
    if len(corners) != 6: continue
    c = tuple(sum(Fr(P[k]) for P in corners)/6 for k in range(4)); V = set(tuple(Fr(x) for x in P) for P in corners)
    rotc = H['rotc']
    typ = 'a' if {rotc(P, c, 3) for P in V} == V else ('b' if {rotc(P, c, 2) for P in V} == V else None)
    if typ is None: continue
    ex.add(frozenset(frozenset(tuple(P) for P in t) for t in cl))
print('exported',len(ex),'le in ex',len(le&ex))
Rs={LE.classify('B',u)[0][1] for u in LE.UNITS}
print('ex with R_u at 0:', sum(1 for X in ex if X & Rs))
