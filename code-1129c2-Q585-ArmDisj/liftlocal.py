"""Lift monotonicity per step, board-free, exhaustive over the 24 engine-good allowed configurations (as hlocal.py c1).
For a lift height lam on Z^4: B-steps need LOWER monotonicity (min lam over hexagon and over new R >= min over R);
C-steps need UPPER monotonicity (max analogues).  Heights: s0=P0+P1, s1=P3, and lesions/controls.
Also prints, per config, the hexagon vertices minus R's (the lifted forward generators)."""
import sys
sys.path.insert(0, '/home/clio/projects/proofs/code-1128-Q597')
src = open('/home/clio/projects/proofs/code-1129-Q585-Hmono/hlocal.py').read().split("rows = []")[0]
exec(src)
HS = {'s0=P0+P1': lambda P: P[0]+P[1], 's1=P3': lambda P: P[3],
      'P1 (b on L0)': lambda P: P[1], 'P2 (a on L1)': lambda P: P[2], 'P2+P3 (a+b on L1)': lambda P: P[2]+P[3],
      'P0 (a on L0)': lambda P: P[0], 'plane k_B': lambda P: P[0]+P[1]+P[2]+P[3], 'plane -k_C=b': lambda P: P[1]+P[3]}
res = {(n, T): [0, 0] for n in HS for T in 'BC'}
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
                b2, ids2 = board(tiles); R2 = migrate.Board.step(b2, ids2[0], D[T]); newR = b2.tiles[R2][1]
                hexv = set(migrate.fr(P) for t in ids for P in b.tiles[t][1])
                extra = sorted(tuple(int(x) for x in P) for P in hexv - set(migrate.fr(P) for P in Rvs))
                word = ''.join('t' if k == 'tri' else 's' for k, _, _ in Fl)
                line = []
                for n, lam in HS.items():
                    vo = [lam(P) for P in Rvs]; vh = [lam(P) for P in hexv]; vn = [lam(P) for P in newR]
                    ok = (min(vh) >= min(vo) and min(vn) >= min(vo)) if T == 'B' else (max(vh) <= max(vo) and max(vn) <= max(vo))
                    res[(n, T)][0] += ok; res[(n, T)][1] += 1; line.append('1' if ok else '0')
                print(T, 'u=', u, 'corner', 'U0' if v == U0 else 'U1', word, 'typ', b2.last, 'extra-verts', extra, 'R', [tuple(int(x) for x in P) for P in Rvs], 'flags', ''.join(line))
print()
for (n, T), (a, m) in res.items(): print(f'{n:22s} {T} {"lower" if T=="B" else "upper"}: {a}/{m}')
