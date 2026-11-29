"""(Arm) reduction test.  For each (SW) pair (x,y) and f = x's first type-b index:
  W_L = tau; pop x; f+1 engine steps toward B; pop y; f+2 engine steps toward C
  W_R = tau; pop x; f+2 engine steps toward C; pop y; f+2 engine steps toward B
(i)  branch identity: W_L and W_R are the same tiling (all tiles incl. both in-flight rhombi as unlabelled cells; nests equal).
(ii) FC2 at W_L: finishing x (B) then y (C) gives SW-left, and finishing y (C) then x (B) gives SW-right.
Prediction (05:15 UTC, before run): (i) holds 987/987.  usage: armred.py S0 S1"""
import sys, copy
exec(open('/home/clio/projects/proofs/code-1128c2-Q585-SW/swfull.py').read().split("if __name__")[0])
def P2(P): return (P[0]+P[2], P[1]+P[3])
def gash(vs): return tuple(sorted(set(P2(P) for P in vs)))
def tl(b): return sorted((k, tuple(sorted(vs))) for k, vs in b.tiles.values())
def nests(b): return [sorted(info['pos']) for info in b.nest]
def steps(b, R, d, n):
    for _ in range(n):
        R = migrate.Board.step(b, R, d)
        if R is None: raise RuntimeError('stuck')
    return R
def finish(b, R, d):
    return b.journey(R, 0, d)
def solo_f(b, x, d):
    bb = copy.deepcopy(b); R = bb.nest[0]['pos'].pop(x); g0 = gash(bb.tiles[R][1]); dv = lambda g: (g[2][0]-g[0][0], g[2][1]-g[0][1])
    for i in range(100):
        R = migrate.Board.step(bb, R, d); g = gash(bb.tiles[R][1])
        if dv(g) not in (dv(g0), (-dv(g0)[0], -dv(g0)[1])): return i
    return None
st = Counter(); S0, S1 = int(sys.argv[1]), int(sys.argv[2])
for k, (key, b0) in enumerate(census()):
    if k < S0 or k >= S1: continue
    for b, dirs in closure(b0):
        S = set(b.nest[0]['pos'])
        for x in corners(S):
            y = (x[0], x[1]-1)
            if y not in S or y not in corners(S - {x}): continue
            dB, dC = unit_dir(dirs['B']), unit_dir(dirs['C'])
            f = solo_f(b, x, dB)
            try:
                WL = copy.deepcopy(b); xL = steps(WL, WL.nest[0]['pos'].pop(x), dB, f+1); yL = steps(WL, WL.nest[0]['pos'].pop(y), dC, f+2)
                WR = copy.deepcopy(b); xR = steps(WR, WR.nest[0]['pos'].pop(x), dC, f+2); yR = steps(WR, WR.nest[0]['pos'].pop(y), dB, f+2)
            except Exception as ex:
                st[('W construction raised', str(ex)[:30])] += 1; continue
            st['pairs'] += 1
            same = tl(WL) == tl(WR) and nests(WL) == nests(WR)
            st[('(i) W_L == W_R as tilings', same)] += 1
            st[('rhombus positions swapped (xL=yR, yL=xR)', gash(WL.tiles[xL][1]) == gash(WR.tiles[yR][1]) and gash(WL.tiles[yL][1]) == gash(WR.tiles[xR][1]))] += 1
            if not same:
                dl = set(tl(WL)) ^ set(tl(WR)); st[('(i) #differing tiles', len(dl))] += 1
            # SW sides
            L = copy.deepcopy(b); mv(L, x, dirs['B']); mv(L, y, dirs['C'])
            Rb = copy.deepcopy(b); mv(Rb, x, dirs['C']); mv(Rb, y, dirs['B'])
            st[('SW holds', tl(L) == tl(Rb))] += 1
            U6 = {(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)}
            def units(vtups):
                out = set()
                for vs in vtups:
                    ps = [P2(P) for P in vs]
                    if len(vs) == 3: out.add(frozenset(ps))
                    elif len(set(ps)) == 4:
                        for i in range(4):
                            for j in range(i+1, 4):
                                a, c = ps[i], ps[j]
                                if (c[0]-a[0], c[1]-a[1]) in U6:
                                    for o in [ps[q] for q in range(4) if q not in (i, j)]: out.add(frozenset((a, c, o)))
                return out
            W = copy.deepcopy(WL); LOG.clear(); finish(W, xL, dB); RX = [units(c) for c in LOG]
            W = copy.deepcopy(WL); LOG.clear(); finish(W, yL, dC); RY = [units(c) for c in LOG]
            ux = set().union(*RX) if RX else set(); uy = set().union(*RY) if RY else set()
            st[('arms from W_L (each run alone) share a unit triangle', bool(ux & uy))] += 1
            for order in ('xy', 'yx'):
                W = copy.deepcopy(WL)
                try:
                    if order == 'xy': finish(W, xL, dB); finish(W, yL, dC)
                    else: finish(W, yL, dC); finish(W, xL, dB)
                    st[('(ii) FC2 at W_L order ' + order + ' == ' + ('SW-left' if order == 'xy' else 'SW-right'), tl(W) == (tl(L) if order == 'xy' else tl(Rb)))] += 1
                except Exception as ex:
                    st[('(ii) order ' + order + ' raised', str(ex)[:30])] += 1
for kk in sorted(st, key=str): print(st[kk], kk)
