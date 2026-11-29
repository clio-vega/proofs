"""Where do the two arms go, relative to the branch apex V = N+u2?  For every nest-A corner (size-5 full closure,
census indices S0..S1): classify arm triangles inside the wedge W = {a+b >= k_B(V), b <= b_V} (vertices).
usage: wedge.py S0 S1"""
import sys
sys.argv = [sys.argv[0], sys.argv[1], sys.argv[2]]
src = open('/home/clio/projects/proofs/code-1128c2-Q585-SW/gcheck.py').read().split("st = Counter(); S0, S1")[0]
exec(src)
st = Counter(); S0, S1 = int(sys.argv[1]), int(sys.argv[2])
def dv(g): return (g[2][0]-g[0][0], g[2][1]-g[0][1])
EX = []
for k, (key, b0) in enumerate(census()):
    if k < S0 or k >= S1: continue
    for b, dirs in closure(b0):
        S = set(b.nest[0]['pos'])
        for x in corners(S):
            XB = jreg(copy.deepcopy(b), x, dirs['B']); XC = jreg(copy.deepcopy(b), x, dirs['C'])
            d0 = dv(XB[0][1])
            f = next((i for i in range(len(XB)) if i+1 < len(XB) and dv(XB[i+1][1]) not in (d0, (-d0[0], -d0[1]))), len(XB)-1)
            if len(XB) <= f+1: st['no B-arm'] += 1; continue
            M = XB[f][1][1]; V = (M[0]+2, M[1]-1)
            # sanity: K[f+1] endpoints {M+D, V}
            K = XB[f+1][1]; st[('K[f+1] = [M+D,V]', {K[0], K[2]} == {(M[0], M[1]+1), V})] += 1
            if len(XC) > f+1:
                H = XC[f+1][1]; st[('H[f+1] = [M-D,V]', {H[0], H[2]} == {(M[0], M[1]-1), V})] += 1
            armB = set().union(*[r[0] for r in XB[f+1:]])
            armC = set().union(*[r[0] for r in XC[f+2:]]) if len(XC) > f+2 else set()
            inW = lambda t: all(p[0]+p[1] >= V[0]+V[1] and p[1] <= V[1] for p in t)
            wB = {t for t in armB if inW(t)}; wC = {t for t in armC if inW(t)}
            st[('B-arm in W', bool(wB), 'C-arm in W', bool(wC))] += 1
            st[('B-arm vertices kB>=kB(V)', all(p[0]+p[1] >= V[0]+V[1] for t in armB for p in t))] += 1
            st[('C-arm vertices b<=b(V)', all(p[1] <= V[1] for t in armC for p in t))] += 1
            if wB and wC and len(EX) < 6: EX.append((x, f, M, sorted(tuple(sorted(t)) for t in wB), sorted(tuple(sorted(t)) for t in wC)))
for kk in sorted(st, key=str): print(st[kk], kk)
for e in EX: print(e)
