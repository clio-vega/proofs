"""Are s0 = P0+P1 and s1 = P3 monotone along journeys, in the H-mono sense?  B: lower (min over new rhombus >= min over old,
hexagon vertices >= min over old rhombus).  C: upper (max analogues).  Whole journeys of every nest-A corner, both targets,
and separately the arm part (B after f, C after f+1).  usage: liftmono.py S0 S1"""
import sys
sys.argv = [sys.argv[0], sys.argv[1], sys.argv[2]]
src = open('/home/clio/projects/proofs/code-1128c2-Q585-SW/gcheck.py').read().split("st = Counter(); S0, S1")[0]
exec(src)
LREG = []
_s6 = migrate.Board.step
def lstep(self, R, d):
    before = dict(self.tiles); R2 = _s6(self, R, d)
    if R2 is not None and RON[0]:
        gone = [before[t][1] for t in before if t not in self.tiles]
        LREG.append((before[R][1], self.tiles[R2][1], gone))
    return R2
migrate.Board.step = lstep
def ljour(b, ij, dv):
    LREG.clear(); REG.clear(); RON[0] = True; t = b.nest[0]['pos'].pop(ij); b.journey(t, 0, unit_dir(dv)); RON[0] = False
    return list(LREG), list(REG)
S0, S1 = int(sys.argv[1]), int(sys.argv[2]); st = Counter()
def dv(g): return (g[2][0]-g[0][0], g[2][1]-g[0][1])
HS = {'s0': lambda P: P[0]+P[1], 's1': lambda P: P[3], 's0+s1': lambda P: P[0]+P[1]+P[3]}
for k, (key, b0) in enumerate(census()):
    if k < S0 or k >= S1: continue
    for b, dirs in closure(b0):
        S = set(b.nest[0]['pos'])
        for x in corners(S):
            for T in 'BC':
                L, R_ = ljour(copy.deepcopy(b), x, dirs[T])
                d0 = dv(R_[0][1]) if R_ else None
                f = next((i for i in range(len(R_)) if i+1 < len(R_) and dv(R_[i+1][1]) not in (d0, (-d0[0], -d0[1]))), len(R_)-1)
                start = f+1 if T == 'B' else f+2
                for name, lam in HS.items():
                    for part, rng in (('whole', range(len(L))), ('arm', range(start, len(L)))):
                        ok = True
                        for i in rng:
                            Rold, Rnew, gone = L[i]
                            vo = [lam(P) for P in Rold]; vn = [lam(P) for P in Rnew]; vs = [lam(P) for vs in gone for P in vs]
                            if T == 'B': good = min(vn) >= min(vo) and min(vs) >= min(vo)
                            else: good = max(vn) <= max(vo) and max(vs) <= max(vo)
                            if not good: ok = False; break
                        st[(T, part, name, 'lower' if T == 'B' else 'upper', ok)] += 1
for kk in sorted(st, key=str): print(st[kk], kk)
