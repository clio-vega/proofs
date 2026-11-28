"""Band height h above side A (in lattice units, forward positive) along whole journeys of every nest-A corner, both targets:
is min h over each step's region >= h(gash line before the step)?  (monotonicity => (G) for the arms)  SIZE-6 variant (census_sized chunk 0): usage: hmono6.py SUB NSUB"""
import sys
src = open('/home/clio/projects/proofs/code-1128c2-Q585-SW/gcheck.py').read().split("st = Counter(); S0, S1")[0]
exec(src)
def hfun(g0, fs):
    P, M, Q = g0; D = (M[0]-P[0], M[1]-P[1])
    TL, TM, TR = fwd3(g0, fs); apex = [p for p in TM if p != M]
    # forward unit u1: the vertex of TL not on the line
    u = [p for p in TL if p not in (P, M, Q)][0]; u = (u[0]-M[0], u[1]-M[1])
    # h(p) = cross(D, p - M) / cross(D, u)
    cr = lambda a, b: a[0]*b[1]-a[1]*b[0]
    den = cr(D, u)
    return lambda p: Fr(cr(D, (p[0]-M[0], p[1]-M[1])), den)
from fractions import Fraction as Fr
st = Counter(); SUB, NSUB = int(sys.argv[1]), int(sys.argv[2]); m6 = 0
for k, (key, b0) in enumerate(census_sized()):
    if k % 24 != 0: continue
    m6 += 1
    if m6 % NSUB != SUB: continue
    try: cl = list(closure(b0))
    except RuntimeError: st['closure exploded'] += 1; continue
    for b, dirs in cl:
        for x in corners(set(b.nest[0]['pos'])):
            for T in 'BC':
                bb = copy.deepcopy(b); XR = jreg(bb, x, dirs[T])
                fs = next((s for s in (1, -1) if XR[0][0] >= set(fwd3(XR[0][1], s))), None)
                if fs is None: st['no fs'] += 1; continue
                h = hfun(XR[0][1], fs)
                gh = [min(h(p) for p in r[1]) for r in XR]   # min height of gash before step j
                ok = all(min(h(p) for t in r[0] for p in t) >= gh[j] for j, r in enumerate(XR))
                mono = all(gh[j+1] >= gh[j] for j in range(len(gh)-1))
                st[(T, 'region min h >= gash min h, all steps', ok)] += 1
                st[(T, 'gash min h nondecreasing', mono)] += 1
for kk in sorted(st, key=str): print(st[kk], kk)
