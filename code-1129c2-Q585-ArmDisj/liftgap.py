"""Values at the arm starts: cB = min s over x's rhombus before B-step f+1 (at K[f+1]); cC = max s over x's rhombus before
C-step f+2 (at H[f+2]); r0 = min s over x's initial rhombus.  Histogram of (cB - r0, cC - r0) for s0, s1.
Also: does every B-arm 'gone' tile have min s >= cB, every C-arm gone tile max s <= cC (the monotone consequence).
usage: liftgap.py S0 S1"""
import sys
sys.argv = [sys.argv[0], sys.argv[1], sys.argv[2]]
exec(open('liftmono.py').read().split("S0, S1 = int")[0])
S0, S1 = int(sys.argv[1]), int(sys.argv[2]); st = Counter()
def dv(g): return (g[2][0]-g[0][0], g[2][1]-g[0][1])
HS = {'s0': lambda P: P[0]+P[1], 's1': lambda P: P[3]}
for k, (key, b0) in enumerate(census()):
    if k < S0 or k >= S1: continue
    for b, dirs in closure(b0):
        S = set(b.nest[0]['pos'])
        for x in corners(S):
            LB, RB = ljour(copy.deepcopy(b), x, dirs['B']); LC, RC = ljour(copy.deepcopy(b), x, dirs['C'])
            d0 = dv(RB[0][1])
            f = next((i for i in range(len(RB)) if i+1 < len(RB) and dv(RB[i+1][1]) not in (d0, (-d0[0], -d0[1]))), len(RB)-1)
            if len(LB) <= f+1 or len(LC) <= f+2: st['an arm is empty'] += 1; continue
            for name, lam in HS.items():
                r0 = min(lam(P) for P in LB[0][0])
                cB = min(lam(P) for P in LB[f+1][0]); cC = max(lam(P) for P in LC[f+2][0])
                st[(name, 'cB-r0', cB-r0, 'cC-r0', cC-r0)] += 1
                okB = all(min(lam(P) for P in vs) >= cB for i in range(f+1, len(LB)) for vs in LB[i][2])
                okC = all(max(lam(P) for P in vs) <= cC for i in range(f+2, len(LC)) for vs in LC[i][2])
                st[(name, 'arm tiles within bounds', okB, okC)] += 1
for kk in sorted(st, key=str): print(st[kk], kk)
