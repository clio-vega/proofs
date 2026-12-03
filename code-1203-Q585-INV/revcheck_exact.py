"""PROVE 2026-12-03 c1, Q585 (INV). Board-free finite lemma REV (extends Q597 localenum/claimU).
For every GOOD forward step configuration G (journey type T in {B,C}, allowed class u, xrule True, across True/None),
with image G' (rotation k about the hexagon centre) and new rhombus R', test for a reverse direction D:
 (R-a) G' passes the x-rule at R' for D;
 (R-b) the engine's rotation for G' under D is the inverse of k;
 (R-c) every hexagon X at R' with x-rule True for D that is COMPATIBLE with G' (tiles equal or interior-disjoint) equals G';
 (R-d) if R' is in nest-A class (0,1), an A-back edge (E_u={v}x[0,v] or E_w=[0,v]x{0}, canonical) of R' is interior to G'.
Directions: d*_B = phi(L0(-1,1)) (u_B, 135 deg), d*_C = phi(L1(-1,0)) (w_C, 165 deg); also -d, and lesions."""
import sys, cmath, itertools
sys.path.insert(0, '/home/clio/projects/proofs/code-1120-Q597')
from fractions import Fraction as Fr
from collections import Counter
import localenum as LE
from claimU import shift, canon_R
from exactsat import overlap as interior_overlap
import claimU
def unit(z): return z/abs(z)
dB, dC = LE.DIR['B'], LE.DIR['C']
I = 1j
NEW = {'B*': unit(LE.phi((-1, 1, 0, 0))), 'C*': unit(LE.phi((0, 0, -1, 0))),
       'B-': -dB, 'C-': -dC, 'Blesion': dB*(-I), 'Clesion': dC*I, 'Bw_B': None}
# sanity: d*_B = d_B rotated +90, d*_C = d_C rotated -90
assert abs(NEW['B*'] - dB*I) < 1e-9, (NEW['B*'], dB*I)
assert abs(NEW['C*'] - dC*(-I)) < 1e-9, (NEW['C*'], dC*(-I))
print('angles deg: dB %.1f dB* %.1f dC %.1f dC* %.1f' % tuple(cmath.phase(z)*180/cmath.pi % 360 for z in (dB, NEW['B*'], dC, NEW['C*'])))
# w_B = w_A rotated -120 (the sjr.py lesion that gave 0/100)
NEW['Bw_B'] = dB*cmath.exp(-2j*cmath.pi/3)
for k, v in NEW.items():
    LE.DIR[k] = v; LE.ETA[k] = (lambda v_: 1)
REV = {'B': ['B*', 'B-', 'Blesion', 'Bw_B'], 'C': ['C*', 'C-', 'Clesion']}
def centre(H):
    V = set().union(*[t[1] for t in H]); zs = LE.convex_hull([LE.phi(P) for P in V])
    cs = [P for P in V if LE.is_corner(LE.phi(P), zs)]; assert len(cs) == 6
    return tuple(sum(Fr(P[i]) for P in cs)/6 for i in range(4))
def rotate(H, c, k): return frozenset((t[0], frozenset(LE.rot_about(P, c, k) for P in t[1])) for t in H)
def norm(H): return frozenset((t[0], frozenset(tuple(int(x) if Fr(x).denominator == 1 else x for x in P) for P in t[1])) for t in H)
st = Counter(); rows = []
GOOD = []
for T in 'BC':
    for u in LE.UNITS:
        if LE.ETA[T](u) == 0: continue
        R, Hs = LE.classify(T, u)
        for typ, H in Hs:
            r = LE.analyse(T, R, typ, set(H))
            if r['xrule'] and r['across'] is not False and r['k'] is not None:
                GOOD.append((T, u, typ, frozenset(H), r, R))
print('good forward configs:', Counter(g[0] for g in GOOD))
CL = {}
def classified(D, u):
    if (D, u) not in CL:
        R, Hs = LE.classify(D, u)
        CL[(D, u)] = (R, [(typ, frozenset(H)) for typ, H in Hs])
    return CL[(D, u)]
for T, u, typ, G, r, R in GOOD:
    c = centre(G); Gp = norm(rotate(G, c, r['k'])); Rp = next(t for t in Gp if t[0] == 'rh')
    un, base = canon_R(Rp); base = tuple(int(x) for x in base)
    # (R-d): A-class back edges
    if un in ((0, 1), (0, -1)):
        v = (0, 1)
        # canonical R=[0,v]x[0,v] at base; recompute base for v=(0,1) orientation
        pts0 = sorted({P[:2] for P in Rp[1]}); pts1 = sorted({P[2:] for P in Rp[1]})
        b0, b1 = pts0[0], pts1[0]
        Eu = frozenset({(b0[0]+v[0], b0[1]+v[1]) + b1, (b0[0]+v[0], b0[1]+v[1]) + (b1[0]+v[0], b1[1]+v[1])})
        Ew = frozenset({b0 + b1, (b0[0]+v[0], b0[1]+v[1]) + b1})
        assert Eu <= Rp[1] and Ew <= Rp[1]
        inner = LE.boundary_edges(Gp)[1]
        st[(T, 'R-d', 'R\' in A-class: back edge interior to G\'', (Eu in inner) or (Ew in inner))] += 1
    else:
        st[(T, 'R-d', 'R\' not in A-class')] += 1
    for D in REV[T]:
        Rc, Xs = classified(D, un)
        a = LE.analyse(D, Rp, typ, set(Gp))
        okA = a['xrule']
        kinv = (6 - r['k']) % 6
        okB = (a['k'] == kinv)
        comp = []
        for typ2, X in Xs:
            Xsh = norm(shift(X, base))
            if Rp not in Xsh: continue
            ax = LE.analyse(D, Rp, typ2, set(Xsh))
            if not ax['xrule']: continue
            ok = all(s == t or not interior_overlap(s, t) for s in Xsh for t in Gp)
            if ok:
                acr = LE.across_edge(D, Rp); inner2 = LE.boundary_edges(Xsh)[1]
                comp.append((Xsh == Gp, None if acr is None else (acr in inner2)))
        okC = all(e for e, _ in comp)
        # engine tie-break: if >1 real candidates, keep those whose across edge is interior. Sufficient for correctness:
        # either G' is the only compatible one, or (G' passes the filter and every other compatible X fails it)
        gp = [a for e, a in comp if e]; oth = [a for e, a in comp if not e]
        okTB = okC or (gp == [True] and all(a is False for a in oth))
        st[(T, D, 'R-c+tiebreak: G\' selected whatever the real candidate set', okTB)] += 1
        st[(T, D, 'R-a xrule(G\')', okA)] += 1
        st[(T, D, 'R-b inverse rotation', okB)] += 1
        st[(T, D, 'R-c no other compatible candidate', okC)] += 1
        st[(T, D, 'ALL R-a,b,(c or tiebreak)', okA and okB and okTB)] += 1
        rows.append((T, u, typ, r['k'], D, okA, a['k'], okC, comp))
for k in sorted(st, key=str): print(st[k], k)
print('--- per config')
for row in rows: print(row)
