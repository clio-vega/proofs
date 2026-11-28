"""Shadow invariant search.  Puzzle = unit triangles of T_n typed '0' (000), '1' (111), 'm' (half of a KT rhombus).
For each (SW) pair and each trunk index i < f (and i = f, the branch):
  X-view: triangles around x's gash midpoint M_i on tau-history (before x's step i)
  Y-view: triangles around y's gash midpoint M_i - D before y's step i, in BOTH second journeys (G on tau;x->B, Gp on tau;x->C)
Compare at each relative triangle position (radius 2.5 around the midpoint): agreement counts.
SIZE-6 variant: census_sized chunk idx%24==0; usage: python3 patch6.py SUB NSUB"""
import sys
src = open('/home/clio/projects/proofs/code-1128c2-Q585-SW/gpath.py').read().split("N0, N1 =")[0]
exec(src)
from fractions import Fraction as Fr
SN = []
_s4 = migrate.Board.step
def snapstep(self, R, d):
    if SNAP[0]: SN.append((tri_types(self), gash(self.tiles[R][1])))
    return _s4(self, R, d)
migrate.Board.step = snapstep; SNAP = [False]
def P2(P): return (P[0]+P[2], P[1]+P[3])
def tri_types(b):
    out = {}
    for t, (k, vs) in b.tiles.items():
        if k == 'tri':
            d = [q-p for p, q in zip(vs[0], vs[1])]
            out[frozenset(P2(P) for P in vs)] = '0' if not (d[2] or d[3]) else '1'
        elif k == 'sq':
            ps = [P2(P) for P in vs]
            # split along the short diagonal (images form a unit rhombus: 4 distinct lattice points)
            for i in range(4):
                for j in range(i+1, 4):
                    a, c = ps[i], ps[j]; dd = (c[0]-a[0], c[1]-a[1])
                    if dd in {(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)}:
                        others = [ps[k] for k in range(4) if k not in (i, j)]
                        for o in others: out[frozenset((a, c, o))] = 'm'
    return out
def journey_snaps(b, ij, dv):
    SN.clear(); SNAP[0] = True
    t = b.nest[0]['pos'].pop(ij); b.journey(t, 0, unit_dir(dv)); SNAP[0] = False
    return list(SN)
def rel(tt, M):
    o = {}
    for tri, ty in tt.items():
        c = tuple(sum(p[k] for p in tri) for k in (0, 1))  # 3*centroid
        rc = (c[0]-3*M[0], c[1]-3*M[1])
        if max(abs(rc[0]), abs(rc[1]), abs(rc[0]+rc[1])) <= 7: o[rc] = ty
    return o
st = Counter(); SUB, NSUB = int(sys.argv[1]), int(sys.argv[2]); m6 = 0
for k, (key, b0) in enumerate(census_sized()):
    if k % 24 != 0: continue
    m6 += 1
    if m6 % NSUB != SUB: continue
    try: cl = list(closure(b0))
    except RuntimeError: st['closure exploded'] += 1; continue
    for b, dirs in cl:
        S = set(b.nest[0]['pos']); cs = corners(S)
        for x in cs:
            y = (x[0], x[1]-1)
            if y not in S or y not in corners(S - {x}): continue
            b1 = copy.deepcopy(b); XK = journey_snaps(b1, x, dirs['B']); YG = journey_snaps(b1, y, dirs['C'])
            b2 = copy.deepcopy(b); XH = journey_snaps(b2, x, dirs['C']); YGp = journey_snaps(b2, y, dirs['B'])
            f = next(i for i in range(min(len(XK), len(XH))) if XK[i][1] != XH[i][1] or i == len(XK)-1)  # first differing snapshot? use trunk lemma instead
            # trunk length from gash positions after steps: XK[i][1] is gash BEFORE step i; first i with different gash before step => i = f+1
            fb = next(i for i in range(1, min(len(XK), len(XH))) if XK[i][1] != XH[i][1]) - 1
            Dv = (XK[0][1][1][0]-YG[0][1][1][0], XK[0][1][1][1]-YG[0][1][1][1])
            for i in range(fb + 1):
                Mx = XK[i][1][1]; vx = rel(XK[i][0], Mx)
                for nm, Y in (('G(L,y->C)', YG), ('Gp(R,y->B)', YGp)):
                    if i >= len(Y): continue
                    My = Y[i][1][1]
                    st[(nm, 'gash at shadow', My == (Mx[0]-Dv[0], Mx[1]-Dv[1]))] += 1
                    vy = rel(Y[i][0], My)
                    for rc in set(vx) | set(vy):
                        st[(nm, 'trunk' if i < fb else 'branch', rc, 'agree' if vx.get(rc) == vy.get(rc) else 'differ')] += 1
for k in sorted(st, key=str): print(st[k], k)
