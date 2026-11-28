"""(G) non-interference: for each (SW) pair, target T for x, and each i <= f, the three forward-triangle positions S_i of y's
gash P[i]-D.  Is S_i touched by any step of x other than step i (incl. branch and arms), or by y's steps j < i?
Also: min height (above side A, in bands) of x's post-trunk regions vs f.  usage: gcheck.py S0 S1"""
import sys
src = open('/home/clio/projects/proofs/code-1128c2-Q585-SW/gpath.py').read().split("N0, N1 =")[0]
exec(src)
REG = []
_s5 = migrate.Board.step
def regstep(self, R, d):
    before = dict(self.tiles); R2 = _s5(self, R, d)
    if R2 is not None and RON[0]:
        gone = [before[t] for t in before if t not in self.tiles and before[t][0] != 'rh']
        REG.append((units(gone), gash(before[R][1])))
    return R2
migrate.Board.step = regstep; RON = [False]
def P2(P): return (P[0]+P[2], P[1]+P[3])
U6 = {(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)}
def units(tiles):
    out = set()
    for k, vs in tiles:
        ps = [P2(P) for P in vs]
        if k == 'tri': out.add(frozenset(ps))
        else:
            for i in range(4):
                for j in range(i+1, 4):
                    a, c = ps[i], ps[j]
                    if (c[0]-a[0], c[1]-a[1]) in U6:
                        for o in [ps[q] for q in range(4) if q not in (i, j)]: out.add(frozenset((a, c, o)))
    return out
def jreg(b, ij, dv):
    REG.clear(); RON[0] = True; t = b.nest[0]['pos'].pop(ij); b.journey(t, 0, unit_dir(dv)); RON[0] = False; return list(REG)
def fwd3(g, fwdsign):
    # g = sorted 3 points of gash; M = middle. forward unit vectors: clockwise of D: D*w^-1, D*w^-2 in Z[w6] coords
    P, M, Q = g; D = (M[0]-P[0], M[1]-P[1])
    def rot(v, k):   # multiply a+b w by w^k (w^-1 = 1 - w ... use w^5)
        a, b = v
        for _ in range(k % 6): a, b = -b, a+b
        return (a, b)
    u2 = rot(D, 5*fwdsign % 6) if fwdsign == 1 else rot(D, 1)
    u1 = rot(D, 4) if fwdsign == 1 else rot(D, 2)
    add = lambda p, v: (p[0]+v[0], p[1]+v[1]); neg = lambda v: (-v[0], -v[1])
    TL = frozenset((add(M, neg(D)), M, add(M, u1))); TM = frozenset((M, add(M, u1), add(M, u2))); TR = frozenset((M, add(M, u2), add(M, D)))
    return TL, TM, TR
st = Counter(); S0, S1 = int(sys.argv[1]), int(sys.argv[2])
for k, (key, b0) in enumerate(census()):
    if k < S0 or k >= S1: continue
    for b, dirs in closure(b0):
        S = set(b.nest[0]['pos']); cs = corners(S)
        for x in cs:
            y = (x[0], x[1]-1)
            if y not in S or y not in corners(S - {x}): continue
            for T, T2 in (('B', 'C'), ('C', 'B')):
                bb = copy.deepcopy(b); XR = jreg(bb, x, dirs[T]); YR = jreg(bb, y, dirs[T2])
                f = next(i for i, r in enumerate(XR) if len(set().union(*[set(t) for t in r[0]])) == 6 and False) if False else None
                # f = first type-b step: region is a side-2 triangle (6 distinct lattice points incl. 3 collinear?) -> use trunk lemma via gash direction change
                dirs_g = [(r[1][2][0]-r[1][0][0], r[1][2][1]-r[1][0][1]) for r in XR]
                f = next(i for i in range(1, len(XR)) if dirs_g[i] != dirs_g[0]) - 1 if any(dg != dirs_g[0] for dg in dirs_g) else len(XR)-1
                # decide forward sign from x's step 0 displacement: next gash midpoint - M must be one of u1,u2
                M0 = XR[0][1][1]; M1 = XR[1][1][1] if len(XR) > 1 else None
                fs = None
                for sgn in (1, -1):
                    TL, TM, TR = fwd3(XR[0][1], sgn)
                    if XR[0][0] >= {TL, TM, TR}: fs = sgn
                st[('fwd sign found', fs is not None)] += 1
                if fs is None: continue
                for i in range(0, min(f, len(YR) - 1) + 1):
                    Sy = set(fwd3(YR[i][1], fs))
                    hit_x = [j for j, r in enumerate(XR) if j != i and r[0] & Sy]
                    hit_y = [j for j in range(i) if YR[j][0] & Sy]
                    ph = 'trunk' if i < f else 'branch'
                    st[(T, ph, 'S_i touched by other x-steps', bool(hit_x))] += 1
                    st[(T, ph, 'S_i touched by earlier y-steps', bool(hit_y))] += 1
                    if hit_x: st[(T, ph, 'x-steps hitting (rel to i)', tuple(j - i for j in hit_x))] += 1
for kk in sorted(st, key=str): print(st[kk], kk)
