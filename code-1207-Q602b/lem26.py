"""The two facts about a nest-C-empty board that the uniqueness lemma uses
(Purbhoo 0705.1184 Lemma 2.6, cited in 2026-12-02-Q585-Sw-phibar.tex Prop c2rig):
 (U) the mosaic is determined by the other two nests -- tested as: among all boards in the
     census with nest C empty, the tiling is a function of nest B;
 (K) nest A and nest B are complements in a rectangle: exists K with nest B = {K-q : q in rect\A}."""
import sys, copy, itertools
from collections import Counter, defaultdict
from boards import all_boards
from eng import *
sys.path.insert(0,'/home/clio/projects/proofs/code-1130c2-Q585-ACM')
from wake import tiling, send

def readout_board(M):
    b = copy.deepcopy(M); u, w = b.nest[2]['u'], b.nest[2]['w']
    E_ = tuple(-a for a in u); N_ = tuple(-a for a in w)
    fl = unique_flock(b, 2, E_, N_)
    dst, out, fr, boxes, s = migrate_flock(b, 2, fl, E_, N_, 'S'); assert dst == 0
    return b

def syts(cells):
    cells=list(cells); n=len(cells); out=[]
    def rec(P,k):
        if k>n: out.append(dict(P)); return
        for c in cells:
            if c in P: continue
            i,j=c
            if (i>0 and (i-1,j) not in P) or (j>0 and (i,j-1) not in P): continue
            P[c]=k; rec(P,k+1); del P[c]
    rec({},1); return out

st = Counter(); byB = defaultdict(set); N = int(sys.argv[1])
for lam, mu, nu, M0 in all_boards(N):
    for P in syts(set(M0.nest[0]['pos'])):
        M = copy.deepcopy(M0)
        for c in sorted(P, key=lambda c: -P[c]):
            Mg = readout_board(M)
            assert len(Mg.nest[2]['pos']) == 0
            A = frozenset(Mg.nest[0]['pos']); B = frozenset(Mg.nest[1]['pos'])
            st['C-empty boards'] += 1
            
            # (K): search for a complement vector K over a small box
            found = None
            for K in itertools.product(range(0, 9), repeat=2):
                rect = set(itertools.product(range(K[0]+1), range(K[1]+1)))
                if not A <= rect: continue
                if {(K[0]-i, K[1]-j) for (i, j) in rect - A} == set(B): found = K; break
            st['(K) complement vector exists'] += (found is not None)
            byB[(found, B)].add((tiling(Mg), A))
            send(M, c)
st['(U) distinct nest-B values'] = len(byB)
st['(U) nest-B values with >1 tiling'] = sum(1 for v in byB.values() if len({t for t,_ in v}) > 1)
st['(U) nest-B values with >1 nest-A'] = sum(1 for v in byB.values() if len({a for _,a in v}) > 1)
for k in sorted(st): print("  %-40s %d" % (k, st[k]))
