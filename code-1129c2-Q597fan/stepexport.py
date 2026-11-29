"""LEAN 2026-11-29 c2: export, for each good configuration of fanstep.py, the engine's new-rhombus class u2.
fanenum.py / nslib.py / migrate unchanged; same loop as fanstep.py, only printing."""
import sys
sys.path.insert(0, '/home/clio/projects/proofs/code-1128-Q597')
from fanenum import *
for T in 'BC':
    for iu, u in enumerate(UNIT):
        if eta(T, u) == 0: continue
        U0, U1 = (u[0], u[1], 0, 0), (0, 0, u[0], u[1]); O = (0, 0, 0, 0)
        Rvs = (O, U0, add(U0, U1), U1)
        z = [G.phi(P) for P in Rvs]
        if sum((z[i].conjugate()*z[(i+1) % 4]).imag for i in range(4)) < 0: Rvs = tuple(reversed(Rvs))
        for cn, v in (('U0', U0), ('U1', U1)):
            i = Rvs.index(v); ef, et = NL.vsub(Rvs[i-1], v), NL.vsub(Rvs[(i+1) % 4], v)
            for F in fillings(v, ef, et):
                tiles = [('rh', Rvs)] + [(k, tile_vs(v, k, c, n)) for k, c, n in F]
                b, ids = board(tiles)
                e, res = NL.classify(b, ids[0], D[T])
                if not res or res[0][0] != 'good': continue
                R2 = migrate.Board.step(b, ids[0], D[T])
                ok, P, M, Q, u2, base = NL.gash(b, R2)
                print(T, iu, u, cn, ''.join(k[0] for k, c, n in F), 'u2=', u2, 'ok', ok, 'eta', eta(T, u2))
