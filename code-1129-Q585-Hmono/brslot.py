"""(Br) intermediate claims.  For every nest-A corner x (size 5, states S0..S1), toward C: f = first type-b index,
displacement of x's step f+1 (first C-arm step) from H[f+1] to H[f+2]: midpoint shift, and whether the gash class changed.
Prediction (hand proof, 2026-11-29): for (SW) corners (y=(c,r-1) a corner of a\\x) the S1 case -- type a with
midpoint shift -D=(0,-1) -- NEVER occurs; for other corners it may.  Also on the B side: x's step f+1 from K[f+1]
(class (1,-1)) is unconstrained (control).  usage: brslot.py S0 S1"""
import sys
src = open('/home/clio/projects/proofs/code-1128c2-Q585-SW/gpath.py').read().split("N0, N1 =")[0]
exec(src)
def mid(g): return g[1]
def dirv(g): return (g[2][0]-g[0][0], g[2][1]-g[0][1])
st = Counter(); S0, S1 = int(sys.argv[1]), int(sys.argv[2])
for k, (key, b0) in enumerate(census()):
    if k < S0 or k >= S1: continue
    for b, dirs in closure(b0):
        S = set(b.nest[0]['pos']); cs = corners(S)
        for x in cs:
            y = (x[0], x[1]-1); sw = y in S and y in corners(S - {x})
            b1 = copy.deepcopy(b); H, _ = path(b1, x, dirs['C'])
            d0 = dirv(H[0]); f = next((i for i in range(1, len(H)) if dirv(H[i]) not in (d0, (-d0[0], -d0[1]))), None)
            if f is None: st['no turn'] += 1; continue
            f -= 1   # H[f+1] is the first non-A gash
            if len(H) <= f+2: st[('SW' if sw else 'other', 'C-turn gash is final (packed)')] += 1; continue
            m1, m2 = mid(H[f+1]), mid(H[f+2]); sh = (m2[0]-m1[0], m2[1]-m1[1])
            same = dirv(H[f+2]) in (dirv(H[f+1]), tuple(-c for c in dirv(H[f+1])))
            case = 'S1 (type a, shift -D)' if (same and sh == (0, -1)) else 'S3 (type a, shift u1)' if (same and sh == (1, -1)) else \
                   'S2 (type b, new class D)' if not same else 'OTHER ' + str(sh)
            st[('SW' if sw else 'other', case)] += 1
for kk in sorted(st, key=str): print(st[kk], kk)
