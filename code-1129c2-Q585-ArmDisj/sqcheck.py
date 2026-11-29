"""Tie-break for (Arm-disj): in each of the 24 good configs, list the fan square's edge vectors (Lambda0 part, Lambda1 part),
and whether it is constant in both s0 and s1.  A tile constant in both has Lambda0 side +-(1,-1) and Lambda1 side +-(1,0)."""
import sys
sys.path.insert(0, '/home/clio/projects/proofs/code-1128-Q597')
src = open('/home/clio/projects/proofs/code-1129-Q585-Hmono/hlocal.py').read().split("rows = []")[0]
exec(src)
s0 = lambda P: P[0]+P[1]; s1 = lambda P: P[3]
for T in 'BC':
    for u in UNIT:
        if eta(T, u) == 0: continue
        U0, U1 = (u[0], u[1], 0, 0), (0, 0, u[0], u[1]); O = (0, 0, 0, 0)
        Rvs = (O, U0, add(U0, U1), U1)
        z = [G.phi(P) for P in Rvs]
        if sum((z[i].conjugate()*z[(i+1) % 4]).imag for i in range(4)) < 0: Rvs = tuple(reversed(Rvs))
        for v in (U0, U1):
            i = Rvs.index(v); ef, et = NL.vsub(Rvs[i-1], v), NL.vsub(Rvs[(i+1) % 4], v)
            for Fl in fillings(v, ef, et):
                tiles = [('rh', Rvs)] + [(k, tile_vs(v, k, c, n)) for k, c, n in Fl]
                b, ids = board(tiles); R = ids[0]
                e, r_ = NL.classify(b, R, D[T])
                if not (r_ and r_[0][0] == 'good'): continue
                for t in ids[1:]:
                    kind, vs = b.tiles[t]
                    if kind == 'tri': continue
                    vs = [tuple(int(x) for x in P) for P in vs]
                    edges = {tuple(q-p for p, q in zip(vs[j], vs[(j+1) % 4])) for j in range(4)}
                    l0 = sorted(e for e in edges if e[2:] == (0, 0)); l1 = sorted(e for e in edges if e[:2] == (0, 0))
                    const = len({s0(P) for P in vs}) == 1 and len({s1(P) for P in vs}) == 1
                    print(T, u, 'corner', 'U0' if v == U0 else 'U1', ''.join('t' if k == 'tri' else 's' for k, _, _ in Fl), 'square L0 sides', l0, 'L1 sides', l1, 'const in s0&s1:', const)
