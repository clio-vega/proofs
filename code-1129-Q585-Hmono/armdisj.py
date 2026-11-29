"""(Arm-disj): for a nest-A corner x, are the regions of x's solo B-journey after step f (B-arm) and of its solo C-journey
after step f+1 (C-arm) interior-disjoint (no common unit triangle)?  SW corners vs other corners.  Also: does the
k_B / k_C pair already separate them (B-arm min k_B > max over C-arm... ) -- recorded as which test separates.
usage: armdisj.py S0 S1"""
import sys
src = open('/home/clio/projects/proofs/code-1128c2-Q585-SW/gcheck.py').read().split("st = Counter(); S0, S1")[0]
exec(src)
st = Counter()
def dv(g): return (g[2][0]-g[0][0], g[2][1]-g[0][1])
def boards():
    if sys.argv[1] == '6':
        RES = int(sys.argv[2])
        for k, (key, b0) in enumerate(census_sized()):
            if k % 24 != RES: continue
            try: cl = list(closure(b0))
            except RuntimeError: st['closure exploded'] += 1; continue
            yield from cl
    else:
        S0, S1 = int(sys.argv[1]), int(sys.argv[2])
        for k, (key, b0) in enumerate(census()):
            if k < S0 or k >= S1: continue
            yield from closure(b0)
if True:
    for b, dirs in boards():
        S = set(b.nest[0]['pos'])
        for x in corners(S):
            y = (x[0], x[1]-1); sw = y in S and y in corners(S - {x})
            XB = jreg(copy.deepcopy(b), x, dirs['B']); XC = jreg(copy.deepcopy(b), x, dirs['C'])
            d0 = dv(XB[0][1]); f = next(i for i, r in enumerate(XB) if r[0] and dv(XB[i+1][1]) not in (d0, (-d0[0], -d0[1]))) if len(XB) > 1 else None
            # f: index of first step whose result is non-A (XB[i] = (region of step i, gash before step i))
            f = next((i for i in range(len(XB)) if i+1 < len(XB) and dv(XB[i+1][1]) not in (d0, (-d0[0], -d0[1]))), len(XB)-1)
            armB = set().union(*[r[0] for r in XB[f+1:]]) if len(XB) > f+1 else set()
            armC = set().union(*[r[0] for r in XC[f+2:]]) if len(XC) > f+2 else set()
            inter = armB & armC
            tag = 'SW' if sw else 'other'
            st[(tag, 'arms interior-disjoint', not inter)] += 1
            if inter:
                st[(tag, '#shared unit triangles', min(len(inter), 9))] += 1
for kk in sorted(st, key=str): print(st[kk], kk)
