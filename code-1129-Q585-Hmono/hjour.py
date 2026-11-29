"""(H-mono) along whole journeys with the GLOBAL height h(a,b) = a - a_A (a_A = a-coordinate of side A; Lemma
hstep's h), not the per-journey h of hmono.py.  Every nest-A corner, both targets.  Also records the classes and
per-step (ii) margin.  usage: hjour.py 5 S0 S1   |   hjour.py 6 RES NSUB SUB   (census_sized idx % 24 == RES)"""
import sys
src = open('/home/clio/projects/proofs/code-1128c2-Q585-SW/gcheck.py').read().split("st = Counter(); S0, S1")[0]
exec(src)
st = Counter(); longest = []
def run(b, dirs):
    S = set(b.nest[0]['pos'])
    for x in corners(S):
        for T in 'BC':
            bb = copy.deepcopy(b)
            aA = {P2(P)[0] for t in bb.nest[0]['pos'].values() for P in bb.tiles[t][1]}
            XR = jreg(bb, x, dirs[T])
            a0 = {p[0] for p in XR[0][1]}
            assert len(a0) == 1; aA = a0.pop()          # the start gash lies on side A: a constant
            h = lambda p: p[0] - aA
            gh = [min(h(p) for p in r[1]) for r in XR]
            ok2 = all(min(h(p) for t in r[0] for p in t) >= gh[j] for j, r in enumerate(XR))
            ok1 = all(gh[j+1] >= gh[j] for j in range(len(gh)-1))
            allpos = all(h(p) >= 0 for r in XR for t in r[0] for p in t)
            st[(T, '(ii) region >= gash min, all steps', ok2)] += 1
            st[(T, '(i) gash min nondecreasing', ok1)] += 1
            st[(T, 'all region vertices h >= 0', allpos)] += 1
            kf = (lambda p: p[0]+p[1]) if T == 'B' else (lambda p: -p[1])
            gk = [min(kf(p) for p in r[1]) for r in XR]
            st[(T, 'K (ii) region >= gash min k', all(min(kf(p) for t in r[0] for p in t) >= gk[j] for j, r in enumerate(XR)))] += 1
            kc = (lambda p: -p[1]) if T == 'B' else (lambda p: p[0]+p[1])
            gc = [min(kc(p) for p in r[1]) for r in XR]
            st[(T, 'CONTROL other-target k: (ii)&(i) hold', all(min(kc(p) for t in r[0] for p in t) >= gc[j] for j, r in enumerate(XR)) and all(gc[j+1] >= gc[j] for j in range(len(gc)-1)))] += 1
            st[(T, 'K (i) gash min k nondecreasing', all(gk[j+1] >= gk[j] for j in range(len(gk)-1)))] += 1
            longest.append((len(XR), T, gh))
mode = sys.argv[1]
if mode == '5':
    S0, S1 = int(sys.argv[2]), int(sys.argv[3])
    for k, (key, b0) in enumerate(census()):
        if k < S0 or k >= S1: continue
        for b, dirs in closure(b0): run(b, dirs)
else:
    RES, NSUB, SUB = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); m6 = 0
    for k, (key, b0) in enumerate(census_sized()):
        if k % 24 != RES: continue
        m6 += 1
        if m6 % NSUB != SUB: continue
        try: cl = list(closure(b0))
        except RuntimeError: st['closure exploded'] += 1; continue
        for b, dirs in cl: run(b, dirs)
for kk in sorted(st, key=str): print(st[kk], kk)
longest.sort(key=lambda z: -z[0])
for L, T, gh in longest[:5]: print('longest', L, T, 'gash-min h:', [int(g) for g in gh])
