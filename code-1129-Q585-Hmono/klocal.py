"""Second potential, board-free and exhaustive: for T=B, k_B(a,b)=a+b (constant along class (1,-1) gashes);
for T=C, k_C(a,b)=-b (constant along class (1,0) gashes).  Same 24 good configurations as hlocal.py (allowed u, v*),
plus the same lesions.  Checks (ii) min k(region) >= min k(gash), (i) min k(new gash) >= min k(gash)."""
import sys
sys.argv = ['x']
src = open('/home/clio/projects/proofs/code-1129-Q585-Hmono/hlocal.py').read().split("rows = []")[0]
exec(src)
KF = {'B': lambda p: p[0]+p[1], 'C': lambda p: -p[1]}
from collections import Counter
st = Counter()
for T in 'BC':
    k = KF[T]
    for u in UNIT:
        allowed = eta(T, u) != 0
        U0, U1 = (u[0], u[1], 0, 0), (0, 0, u[0], u[1]); O = (0, 0, 0, 0)
        Rvs = (O, U0, add(U0, U1), U1)
        z = [G.phi(P) for P in Rvs]
        if sum((z[i].conjugate()*z[(i+1) % 4]).imag for i in range(4)) < 0: Rvs = tuple(reversed(Rvs))
        for v in (U0, U1):
            i = Rvs.index(v); ef, et = NL.vsub(Rvs[i-1], v), NL.vsub(Rvs[(i+1) % 4], v)
            for Fl in fillings(v, ef, et):
                tiles = [('rh', Rvs)] + [(kk, tile_vs(v, kk, c, n)) for kk, c, n in Fl]
                b, ids = board(tiles); R = ids[0]
                e, res = NL.classify(b, R, D[T]); verdict = res[0][0] if res else 'x-fail'
                g = set(P2(P) for P in Rvs); gmin = min(k(p) for p in g)
                reg = set(P2(P) for t in ids for P in b.tiles[t][1]); ii = min(k(p) for p in reg) - gmin
                if verdict == 'good' and allowed:
                    b2, ids2 = board(tiles); R2 = migrate.Board.step(b2, ids2[0], D[T]); news = [b2.tiles[R2][1]]; grp = 'P1 good'
                else:
                    typ, news = manual_newR(b, R, frozenset(ids), D[T]); news = news or []
                    grp = 'lesion other-corner' if allowed else 'lesion forbidden-u'
                i_ = [min(k(P2(P)) for P in nv) - gmin for nv in news]
                good = ii >= 0 and bool(i_) and all(x >= 0 for x in i_)
                st[(grp, T, cls(u), 'holds', good)] += 1
for kk in sorted(st, key=str): print(st[kk], kk)
