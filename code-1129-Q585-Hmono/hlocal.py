"""(H-mono) per step, board-free and exhaustive.  h(a,b) = a (+const), the sign calibrated by hsign.py.
For T in {B,C}, every unit u, both obtuse corners v of R=[0,U0]+[0,U1], every filling of the 210-degree fan at v
(fanenum.fillings, exhaustive): build the 4-tile board R+fan, run the engine's candidate test, and record
  region  = psi of every vertex of the 4 tiles (F is psi of the Z^4 lifts, tile by tile),
  gash    = psi of R,  new gash = psi of R after the rotation.
Checks (ii) min h(region) >= min h(gash) and (i) min h(new gash) >= min h(gash).
For the engine-good configurations (allowed u, corner v*) the new gash is the ENGINE's (Board.step).  For lesions
(other corner / forbidden u) the rotation is applied by hand with the engine's own k-rule (rotc + axis test)."""
import sys
sys.path.insert(0, '/home/clio/projects/proofs/code-1128-Q597')
from fanenum import *
from fractions import Fraction as Fr
def P2(P): return (P[0]+P[2], P[1]+P[3])
h = lambda p: p[0]
def cls(u): return u if (u[0] > 0 or (u[0] == 0 and u[1] > 0)) else (-u[0], -u[1])
def side(P, Q, z):   # sign of cross(Q-P, z-P) in the a+bw lattice (w at 60 deg): cross((a,b),(c,d)) ~ ad-bc
    x1, y1 = Q[0]-P[0], Q[1]-P[1]; x2, y2 = z[0]-P[0], z[1]-P[1]; c = x1*y2 - y1*x2
    return (c > 0) - (c < 0)
def manual_newR(b, R, S, d):
    c = tuple(sum(Fr(P[k]) for P in b.boundary_cycle(S)) / 6 for k in range(4))  # boundary_cycle may include straight pts
    cyc = b.boundary_cycle(S); zz = [G.phi(P) for P in cyc]; m_ = len(zz)
    cyc = [cyc[i] for i in range(m_) if abs(((zz[i]-zz[i-1]).conjugate()*(zz[(i+1) % m_]-zz[i])).imag) > 1e-9]
    c = tuple(sum(Fr(P[k]) for P in cyc) / 6 for k in range(4)); V = set(migrate.fr(P) for P in cyc)
    def rotc(P, k): return migrate.norm(tuple(a+b_ for a, b_ in zip(c, migrate.prot(tuple(Fr(p)-q for p, q in zip(P, c)), k))))
    if set(rotc(P, 3) for P in V) == V: typ, ks = 'a', [3]
    elif set(rotc(P, 2) for P in V) == V:
        typ = 'b'; rot = d.conjugate(); ks = []
        for k in (2, 4):
            vs = [rotc(P, k) for P in b.tiles[R][1]]; z = [G.phi(P)*rot for P in vs]
            if any(abs((z[i]-z[(i+1) % 4]).imag) < 1e-9 or abs((z[i]-z[(i+1) % 4]).real) < 1e-9 for i in range(4)): ks.append(k)
    else: return None, None
    return typ, [[rotc(P, k) for P in b.tiles[R][1]] for k in ks]
rows = []
for T in 'BC':
    for u in UNIT:
        allowed = eta(T, u) != 0
        U0, U1 = (u[0], u[1], 0, 0), (0, 0, u[0], u[1]); O = (0, 0, 0, 0)
        Rvs = (O, U0, add(U0, U1), U1)
        z = [G.phi(P) for P in Rvs]
        if sum((z[i].conjugate()*z[(i+1) % 4]).imag for i in range(4)) < 0: Rvs = tuple(reversed(Rvs))
        for v in (U0, U1):
            i = Rvs.index(v); ef, et = NL.vsub(Rvs[i-1], v), NL.vsub(Rvs[(i+1) % 4], v)
            for Fl in fillings(v, ef, et):
                tiles = [('rh', Rvs)] + [(k, tile_vs(v, k, c, n)) for k, c, n in Fl]
                b, ids = board(tiles); R = ids[0]
                word = ''.join('t' if k == 'tri' else 's' for k, _, _ in Fl)
                e, res = NL.classify(b, R, D[T])
                verdict = res[0][0] if res else 'x-fail'
                g = sorted(set(P2(P) for P in Rvs)); gmin = min(h(p) for p in g)
                reg = set(P2(P) for t in ids for P in b.tiles[t][1])
                ii = min(h(p) for p in reg) - gmin
                Pg, Qg = g[0], g[2]
                sides = {side(Pg, Qg, p) for p in reg} - {0}
                Dside = side(Pg, Qg, (Pg[0], Pg[1]+1))   # side of +D=(0,1) from P
                fwd = ('+D' if sides == {Dside} else '-D') if len(sides) == 1 and Dside != 0 else ('h+' if sides == {side(Pg, Qg, (Pg[0]+1, Pg[1]))} else 'h-')
                if verdict == 'good' and allowed:
                    b2, ids2 = board(tiles); R2 = migrate.Board.step(b2, ids2[0], D[T]); typ = b2.last
                    news = [b2.tiles[R2][1]]; src = 'engine'
                else:
                    typ, news = manual_newR(b, R, frozenset(ids), D[T]); src = 'manual'
                    if news is None: news = []
                i_ = [min(h(P2(P)) for P in nv) - gmin for nv in news]
                rows.append(dict(T=T, u=u, cls=cls(u), allowed=allowed, corner='U0' if v == U0 else 'U1', word=word,
                                 verdict=verdict, typ=typ, side=fwd, ii=ii, i=i_, src=src))
def ok(r): return bool(r['ii'] >= 0 and r['i'] and all(x >= 0 for x in r['i']))
print('%-2s %-8s %-8s %-4s %-4s %-6s %-3s %-3s %3s %-10s %s' % ('T', 'u', 'class', 'alw', 'cor', 'verd', 'fil', 'typ', 'ii', 'i(new)', 'side'))
for r in rows:
    print('%-2s %-8s %-8s %-4s %-4s %-6s %-3s %-3s %3d %-10s %s %s' % (r['T'], r['u'], r['cls'], 'Y' if r['allowed'] else 'n', r['corner'],
          r['verdict'], r['word'], r['typ'], r['ii'], r['i'], r['side'], r['src']))
print()
good = [r for r in rows if r['allowed'] and r['verdict'] == 'good']
print('P1 engine-good allowed configs:', len(good), ' (ii)&(i) hold:', sum(1 for r in good if ok(r)))
for c in sorted({r['cls'] for r in good}):
    for T in 'BC':
        g = [r for r in good if r['cls'] == c and r['T'] == T]
        if g: print('   T=%s class %s: %d configs, sides %s, (ii)&(i) %d/%d' % (T, c, len(g), sorted({r['side'] for r in g}), sum(ok(r) for r in g), len(g)))
other = [r for r in rows if r['allowed'] and r['verdict'] != 'good']
print('P3 lesion other corner (allowed u):', len(other), ' hold:', sum(1 for r in other if ok(r)))
for c in sorted({r['cls'] for r in other}):
    for T in 'BC':
        g = [r for r in other if r['cls'] == c and r['T'] == T]
        if g: print('   T=%s class %s: fail (ii) %d/%d, fail (i) %d/%d; failing fillings %s' % (T, c, sum(r['ii'] < 0 for r in g), len(g),
              sum(any(x < 0 for x in r['i']) for r in g), len(g), sorted({r['word'] for r in g if not ok(r)})))
forb = [r for r in rows if not r['allowed']]
print('P4 forbidden u, all corners:', len(forb))
for c in sorted({r['cls'] for r in forb}):
    for T in 'BC':
        for vd in ('good', 'bad', 'x-fail'):
            g = [r for r in forb if r['cls'] == c and r['T'] == T and r['verdict'] == vd]
            if g: print('   T=%s class %s verdict %-6s: n=%d fail(ii) %d fail(i) %d' % (T, c, vd, len(g), sum(r['ii'] < 0 for r in g), sum(any(x < 0 for x in r['i']) for r in g)))
