"""Route 1: lift heights. For each nest-A corner, map each arm unit triangle to the tau-tile covering it (Z^4 vertices),
and test integer lift heights lam = (l0 on Lambda0=(P0,P1), l1 on Lambda1=(P2,P3)), coefficients in -2..2, for strict
separation of tile centroids: min over B-arm > max over C-arm.  Report how many lam work for every corner.
Plane heights are the diagonal l0 == l1 (control: must fail globally, c1 cone argument).
usage: liftsep.py S0 S1"""
import sys, itertools
sys.argv = [sys.argv[0], sys.argv[1], sys.argv[2]]
src = open('/home/clio/projects/proofs/code-1128c2-Q585-SW/gcheck.py').read().split("st = Counter(); S0, S1")[0]
exec(src)
S0, S1 = int(sys.argv[1]), int(sys.argv[2])
def dv(g): return (g[2][0]-g[0][0], g[2][1]-g[0][1])
LAMS = [l for l in itertools.product(range(-2, 3), repeat=4) if any(l)]
alive = set(LAMS); ncorner = 0; st = Counter()
for k, (key, b0) in enumerate(census()):
    if k < S0 or k >= S1: continue
    for b, dirs in closure(b0):
        cover = {}
        for t, (kind, vs) in b.tiles.items():
            if kind == 'rh': continue
            for tri in units([(kind, vs)]): cover[tri] = vs
        S = set(b.nest[0]['pos'])
        for x in corners(S):
            XB = jreg(copy.deepcopy(b), x, dirs['B']); XC = jreg(copy.deepcopy(b), x, dirs['C'])
            d0 = dv(XB[0][1])
            f = next((i for i in range(len(XB)) if i+1 < len(XB) and dv(XB[i+1][1]) not in (d0, (-d0[0], -d0[1]))), len(XB)-1)
            armB = set().union(*[r[0] for r in XB[f+1:]]) if len(XB) > f+1 else set()
            armC = set().union(*[r[0] for r in XC[f+2:]]) if len(XC) > f+2 else set()
            if not armB or not armC: st['one arm empty'] += 1; continue
            ncorner += 1
            cen = lambda vs: [sum(P[i] for P in vs)/len(vs) for i in range(4)]
            CB = [cen(cover[t]) for t in armB]; CC = [cen(cover[t]) for t in armC]
            dead = set()
            for l in alive:
                val = lambda c: sum(li*ci for li, ci in zip(l, c))
                if min(map(val, CB)) <= max(map(val, CC)): dead.add(l)
            alive -= dead
print('corners with both arms', ncorner, dict(st))
print('surviving lam (l0a,l0b,l1a,l1b):', len(alive), sorted(alive)[:40])
print('plane (l0==l1) survivors:', [l for l in alive if l[:2] == l[2:]])
