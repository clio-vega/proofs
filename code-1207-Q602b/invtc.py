"""Fresh measurement of the two engine-fidelity premises on the WIDER census
(all lam, all mu, c^nu_{lam mu}>=1 -- code-1202c2/tc.py filtered len(lam)==2 and c>=2),
plus the Lemma-2.6 complement fact used by the uniqueness lemma."""
import sys, copy
from collections import Counter
from boards import all_boards
from eng import *
sys.path.insert(0,'/home/clio/projects/proofs/code-1130c2-Q585-ACM')
from wake import tiling, send

def readout_board(M):
    b = copy.deepcopy(M); u, w = b.nest[2]['u'], b.nest[2]['w']
    E_ = tuple(-a for a in u); N_ = tuple(-a for a in w)
    fl = unique_flock(b, 2, E_, N_)
    arr = []; orig = b.journey
    def jr(t, src, d, **kw):
        r = orig(t, src, d, **kw)
        if r[1] == 0: arr.append(r[2])
        return r
    b.journey = jr
    dst, out, fr, boxes, s = migrate_flock(b, 2, fl, E_, N_, 'S'); del b.journey
    assert dst == 0
    g = {ij: out[t] for ij, t in b.nest[0]['pos'].items() if t in out}
    return b, g, arr

def sendC(b, ij):
    info = b.nest[0]; t = info['pos'].pop(ij)
    R, X, ij2, s = b.journey(t, 0, unit_dir(info['u'])); return X, ij2
def sendB(b, ij):
    info = b.nest[0]; t = info['pos'].pop(ij)
    R, X, ij2, s = b.journey(t, 0, unit_dir(info['w'])); return X, ij2

def std_order(g): return sorted(g, key=lambda c: (g[c], c[0]))

def syts(cells):
    cells = list(cells); n = len(cells); out = []
    def rec(P, k):
        if k > n: out.append(dict(P)); return
        for c in cells:
            if c in P: continue
            i, j = c
            if (i>0 and (i-1,j) not in P) or (j>0 and (i,j-1) not in P): continue
            P[c] = k; rec(P, k+1); del P[c]
    rec({}, 1); return out

st = Counter(); N = int(sys.argv[1])
for lam, mu, nu, M0 in all_boards(N):
    for P in syts(set(M0.nest[0]['pos'])):
        M = copy.deepcopy(M0)
        for c in sorted(P, key=lambda c: -P[c]):
            Mg, g, arr = readout_board(M)
            st['states'] += 1
            st['ARR arrival = increasing std g'] += (arr == std_order(g))
            Minv = copy.deepcopy(Mg)
            for d in reversed(std_order(g)): sendC(Minv, d)
            st['INV reversed C-sends recover M'] += (tiling(Minv) == tiling(M))
            # Lemma 2.6: on M^g (nest C empty) nest A and nest B are complements K-e
            sig = set(Mg.nest[0]['pos']); Bn = set(Mg.nest[1]['pos'])
            st['Mg nest C empty'] += (len(Mg.nest[2]['pos']) == 0)
            d_, nd = max(i for i,j in sig|Bn)+1 if sig|Bn else (0,0), 0
            K = None
            # K = (d-1, n-d-1): infer from the rectangle both nests live in
            allc = sig | Bn
            K = (max(i for i,j in allc), max(j for i,j in allc)) if allc else (0,0)
            comp = {(K[0]-i, K[1]-j) for (i,j) in sig}
            st['nest B = K - nest A (complement)'] += (comp == Bn)
            pred, e = fslide(g, c)
            Mc = copy.deepcopy(M); lc = sendB(Mc, c)
            Mcg, g2, _ = readout_board(Mc)
            Mge = copy.deepcopy(Mg); le = sendB(Mge, e)
            st['TC tiling((M_c)^g) == tiling(M^g.(e->B))'] += (tiling(Mcg) == tiling(Mge))
            st['TC equal B-landings'] += (lc == le)
            st['J1 g(M_c) = fslide(g,c)'] += (g2 == pred)
            send(M, c)
for k in sorted(st): print("  %-44s %d" % (k, st[k]))
