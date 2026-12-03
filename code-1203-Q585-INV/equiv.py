"""PROVE 2026-12-03 c1: engine equivariance under rho = rotation by -120 deg (prot k=4) + translation, mapping nest C->A,
A->B, B->C with frames. Check: for every readout journey (C -> A along w_C) on census boards, rho(journey(L)) ==
journey(rho(L)) from nest A along w_A (tiling and landing cell). Lesion: rotation by +120 (k=2) with the same nest relabel."""
import sys, copy
sys.path.insert(0, '/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0, '/home/clio/projects/proofs/code-1130c2-Q585-ACM')
from common import *
from wake import tiling
import migrate as MG
from collections import Counter
def rho_board(L, k):
    """nest perm: new A = rho(old C), new B = rho(old A), new C = rho(old B)"""
    XC = L.nest[2]['X']; XA = L.nest[0]['X']
    t = MG.psub(XA, MG.prot(XC, k))
    f = lambda P: MG.norm(MG.padd(MG.prot(P, k), t))
    b = MG.Board.__new__(MG.Board); b.tiles = {}; b.edges = {}; b.nid = 0
    idmap = {}
    for tid, (kind, vs) in L.tiles.items(): idmap[tid] = b.add(kind, tuple(f(P) for P in vs))
    b.nest = []
    for old in (2, 0, 1):
        o = L.nest[old]
        b.nest.append(dict(X=f(o['X']), u=MG.norm(MG.prot(o['u'], k)), w=MG.norm(MG.prot(o['w'], k)),
                           pos={ij: idmap[t] for ij, t in o['pos'].items()}))
    return b, f, idmap
st = Counter()
for lam, mu, nt, T0, cc in census(int(sys.argv[1])):
    L0 = mosaic_of(T0, nt)
    for k, tag in ((4, 'rho -120'), (2, 'lesion +120')):
        R, f, idmap = rho_board(L0, k)
        st[(tag, 'frames match engine (X,u,w) of target nests')] += all(R.nest[i]['X'] == L0.nest[i]['X'] and R.nest[i]['u'] == L0.nest[i]['u'] and R.nest[i]['w'] == L0.nest[i]['w'] for i in range(3))
        if k == 2: continue
        for c in list(L0.nest[2]['pos']):
            S = set(L0.nest[2]['pos'])
            if (c[0]+1, c[1]) in S or (c[0], c[1]+1) in S: continue
            b = copy.deepcopy(L0); t = b.nest[2]['pos'].pop(c)
            try: X, y = b.journey(t, 2, unit_dir(b.nest[2]['w']))[1:3]
            except Exception as ex: st['L journey error'] += 1; continue
            Rb = copy.deepcopy(R); t2 = Rb.nest[0]['pos'].pop(c)
            try: X2, y2 = Rb.journey(t2, 0, unit_dir(Rb.nest[0]['w']))[1:3]
            except Exception as ex: st['rho(L) journey error'] += 1; continue
            st['n'] += 1
            img = frozenset((kd, frozenset(f(P) for P in vs)) for kd, vs in tiling(b))
            st['rho(journey(L)) == journey(rho(L)) tiling'] += img == tiling(Rb)
            st['landing nest maps (C->A lands A <=> A->B lands B) and same cell'] += (X == 0 and X2 == 1 and y == y2)
for k in sorted(st, key=str): print(st[k], k)
