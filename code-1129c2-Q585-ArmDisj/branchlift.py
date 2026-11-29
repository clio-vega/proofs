"""Board-free: the branch step f is the type-b ('tst') configuration of class (0,1) at v*, the same tiles for both targets.
Apply the B-turn and the C-turn (engine Board.step on the 4-tile board) and compare
   cB = min s over R^B_{f+1}   with   cC' = max s over R^C_{f+1}   for s in {s0, s1}.
Lesions: the plane heights k_B, -k_C (which are each monotone for only one target)."""
import sys
sys.path.insert(0, '/home/clio/projects/proofs/code-1128-Q597')
src = open('/home/clio/projects/proofs/code-1129-Q585-Hmono/hlocal.py').read().split("rows = []")[0]
exec(src)
HS = {'s0': lambda P: P[0]+P[1], 's1': lambda P: P[3], 'kB plane': lambda P: P[0]+P[1]+P[2]+P[3], '-kC plane (b)': lambda P: P[1]+P[3]}
for u in [(0, 1), (0, -1)]:
    U0, U1 = (u[0], u[1], 0, 0), (0, 0, u[0], u[1]); O = (0, 0, 0, 0)
    Rvs = (O, U0, add(U0, U1), U1)
    z = [G.phi(P) for P in Rvs]
    if sum((z[i].conjugate()*z[(i+1) % 4]).imag for i in range(4)) < 0: Rvs = tuple(reversed(Rvs))
    for v in (U0, U1):
        i = Rvs.index(v); ef, et = NL.vsub(Rvs[i-1], v), NL.vsub(Rvs[(i+1) % 4], v)
        for Fl in fillings(v, ef, et):
            word = ''.join('t' if k == 'tri' else 's' for k, _, _ in Fl)
            tiles = [('rh', Rvs)] + [(k, tile_vs(v, k, c, n)) for k, c, n in Fl]
            new = {}
            for T in 'BC':
                b, ids = board(tiles); e, r_ = NL.classify(b, ids[0], D[T])
                if not (r_ and r_[0][0] == 'good'): break
                R2 = migrate.Board.step(b, ids[0], D[T]); new[T] = (b.last, [tuple(int(x) for x in P) for P in b.tiles[R2][1]])
            if len(new) < 2: continue
            print('u', u, 'corner', 'U0' if v == U0 else 'U1', word, 'types', new['B'][0], new['C'][0])
            print('   R_f', [tuple(int(x) for x in P) for P in Rvs], ' R^B', new['B'][1], ' R^C', new['C'][1])
            for n, lam in HS.items():
                cB = min(lam(P) for P in new['B'][1]); cC = max(lam(P) for P in new['C'][1]); r0 = min(lam(P) for P in Rvs)
                print(f'   {n:14s} min_R_f={r0}  cB=min R^B={cB}  cC\'=max R^C={cC}   cC\'<=cB: {cC <= cB}')
