"""Candidate lemma for (Arm-disj), 'row order': in every band B_j (h in [j,j+1]), every unit triangle of x's solo B-arm
has larger b-centroid than every unit triangle of its solo C-arm.  Also the weaker 'per band, intervals of b do not interleave'.
usage: rowsep.py S0 S1"""
import sys
sys.argv = [sys.argv[0], sys.argv[1], sys.argv[2]]
src = open('/home/clio/projects/proofs/code-1128c2-Q585-SW/gcheck.py').read().split("st = Counter(); S0, S1")[0]
exec(src)
st = Counter(); S0, S1 = int(sys.argv[1]), int(sys.argv[2])
def dv(g): return (g[2][0]-g[0][0], g[2][1]-g[0][1])
for k, (key, b0) in enumerate(census()):
    if k < S0 or k >= S1: continue
    for b, dirs in closure(b0):
        for x in corners(set(b.nest[0]['pos'])):
            XB = jreg(copy.deepcopy(b), x, dirs['B']); XC = jreg(copy.deepcopy(b), x, dirs['C'])
            d0 = dv(XB[0][1])
            f = next((i for i in range(len(XB)) if i+1 < len(XB) and dv(XB[i+1][1]) not in (d0, (-d0[0], -d0[1]))), len(XB)-1)
            armB = set().union(*[r[0] for r in XB[f+1:]]) if len(XB) > f+1 else set()
            armC = set().union(*[r[0] for r in XC[f+2:]]) if len(XC) > f+2 else set()
            band = lambda t: min(p[0] for p in t); bc = lambda t: sum(p[1] for p in t)
            ok = True; touch = False
            for j in {band(t) for t in armB} & {band(t) for t in armC}:
                touch = True
                if min(bc(t) for t in armB if band(t) == j) <= max(bc(t) for t in armC if band(t) == j): ok = False
            st[('row order B right of C (b-centroid), every shared band', ok)] += 1
            st[('arms share some band', touch)] += 1
for kk in sorted(st, key=str): print(st[kk], kk)
