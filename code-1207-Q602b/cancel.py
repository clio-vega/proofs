"""Is the rect(H)=rect(H') hypothesis of the Cancellation Lemma removable?
Test the base case rho = empty: from N = M^g (nest C empty, A-ideal sigma), send ALL of sigma
to C in two different standard orders and compare the resulting boards.
Purbhoo Lemma 2.6 predicts the final board (nest A empty) is UNIQUE, hence independent of the
order -- which makes cancellation FALSE without the rect hypothesis."""
import sys, copy, itertools
from collections import Counter
from boards import all_boards
from eng import *
sys.path.insert(0,'/home/clio/projects/proofs/code-1130c2-Q585-ACM')
from wake import tiling

def readout_board(M):
    b = copy.deepcopy(M); u, w = b.nest[2]['u'], b.nest[2]['w']
    E_ = tuple(-a for a in u); N_ = tuple(-a for a in w)
    fl = unique_flock(b, 2, E_, N_)
    dst, out, fr, boxes, s = migrate_flock(b, 2, fl, E_, N_, 'S'); assert dst == 0
    g = {ij: out[t] for ij, t in b.nest[0]['pos'].items() if t in out}
    return b, g

def sendC(b, ij):
    info = b.nest[0]; t = info['pos'].pop(ij)
    R, X, ij2, s = b.journey(t, 0, unit_dir(info['u'])); return X, ij2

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

st = Counter()
for lam, mu, nu, M0 in all_boards(int(sys.argv[1])):
    Mg, g = readout_board(M0)
    sigma = set(Mg.nest[0]['pos'])
    if len(sigma) < 2: continue
    Hs = syts(sigma)
    if len(Hs) < 2: continue
    st['boards'] += 1
    res = []
    for H in Hs[:8]:
        b = copy.deepcopy(Mg)
        for d in sorted(H, key=lambda c: -H[c]): sendC(b, d)
        res.append(tiling(b))
    st['orders compared'] += len(res)
    st['all final boards EQUAL (rho=empty)'] += (len(set(res)) == 1)
    st['distinct final boards'] += len(set(res)) - 1
for k in sorted(st): print(k, st[k])
