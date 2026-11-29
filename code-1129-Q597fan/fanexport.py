"""LEAN 2026-11-29: export fanenum.py's 72 rows (T, u, corner, filling) with the ENGINE's verdict, as Lean data.
Imports fanenum.py unchanged (its __main__ block does not run) and repeats its loop body only to collect rows."""
import sys
sys.path.insert(0, '/home/clio/projects/proofs/code-1128-Q597')
import fanenum as FE, nslib as NL
rows = []
for T in 'BC':
    for iu, u in enumerate(FE.UNIT):
        U0, U1 = (u[0], u[1], 0, 0), (0, 0, u[0], u[1]); O = (0, 0, 0, 0)
        Rvs = (O, U0, FE.add(U0, U1), U1)
        z = [FE.G.phi(P) for P in Rvs]; area = sum((z[i].conjugate()*z[(i+1) % 4]).imag for i in range(4))
        if area < 0: Rvs = tuple(reversed(Rvs))
        for cname, v in (('U0', U0), ('U1', U1)):
            i = Rvs.index(v); prev, nxt = Rvs[i-1], Rvs[(i+1) % 4]
            Fs = FE.fillings(v, NL.vsub(prev, v), NL.vsub(nxt, v))
            for F in Fs:
                tiles = [('rh', Rvs)] + [(k, FE.tile_vs(v, k, c, n)) for k, c, n in F]
                b, ids = FE.board(tiles)
                e, res = NL.classify(b, ids[0], FE.D[T])
                full = [r for r in res if r[2] == frozenset(ids)]
                verdict = full[0][0] if full else 'x-fail'
                word = ''.join('t' if k == 'tri' else 's' for k, _, _ in F)
                rows.append((T, iu, cname, word, [vs for _, vs in tiles[1:]], verdict))
assert len(rows) == 72, len(rows)
def p4(P): return f"(({P[0]}, {P[1]}), ({P[2]}, {P[3]}))"
out = ["/-- 72 rows exported by `proofs/code-1129-Q597fan/fanexport.py` (fanenum.py + nslib.py unchanged). -/",
       "def engineRows : List EngRow := ["]
body = []
for T, iu, c, w, tl, vd in rows:
    tls = "[" + ", ".join("[" + ", ".join(p4(P) for P in vs) + "]" for vs in tl) + "]"
    body.append(f"  ⟨.{T}, {iu}, .{c}, \"{w}\", {tls}, .{vd.replace('-', '')}⟩")
out.append(",\n".join(body)); out.append("]")
open('engineRows.lean.txt', 'w').write("\n".join(out) + "\n")
from collections import Counter
print(len(rows), Counter(r[5] for r in rows))
