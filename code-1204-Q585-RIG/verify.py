"""Independent check of Lemma 2.6 (alpha empty) and of every intermediate lemma of the proof.
For each beta in the d x m box: enumerate ALL tilings of the hexagon with nest A empty, nest B = beta,
and nest C free (any nest-C cells allowed, then filtered to a partition).  No migration engine used.
Checks:  U  unique;  CMP  gamma = beta^vee;
 L1 parallelogram types subset of {0x90, 60x150, 60x30(B), 120x90(C), 120x30};
 L2 u0-columns equal length per level, interior u60/u120 ribbons length 0  (via: 0-triangle f1 depends on level only);
 L2' reflected: 1-triangle f0 depends on u150-level only;
 TRI #0-tri = d^2, #1-tri = m^2;  PU  no 120x30 squares;
 T0  #(0x90) = |beta|,  T1 #(60x150) = |gamma|;  BAND V_j crosses exactly band d - beta'_j (or none).
"""
import sys, time
sys.path.insert(0, '/home/clio/projects/code-1005c3-mosaic')
import mosaic as M
from collections import defaultdict
from census import comp, cells

def parts(d, m):
    if d == 0: yield (); return
    for k in range(m, -1, -1):
        for p in parts(d-1, k): yield (k,) + p

def pdirs(t):
    X = M.sub(t[1], t[0]); Y = M.sub(t[3], t[0])
    return tuple(sorted({M.DIR2ANG[X] % 180, M.DIR2ANG[Y] % 180}))

def run(n, d, lesion=False):
    m = n - d
    verts, nests = M.hexagon(n, d)
    idx, _ = M.nest_index(n, d)
    allC = [M.nest_cell(nests['C'], i, j) for i in range(d) for j in range(m)]
    bad = defaultdict(int); total = 0; boards = 0
    for beta in parts(d, m):
        beta = tuple(x for x in beta if x)
        alpha = ((1,) if lesion else ())
        forced = [M.nest_cell(nests['A'], i, j) for (i, j) in cells(alpha)] + \
                 [M.nest_cell(nests['B'], i, j) for (i, j) in cells(beta)]
        Ts = M.tilings(verts, forced=tuple(forced), allowed_rhombi=set(forced) | set(allC))
        good = []
        for T in Ts:
            cc = {idx[t][1:] for t in T if M.tile_kind(t) == M.RHOMB and idx[t][0] == 'C'}
            g = M._cells_to_partition(cc)
            if g is not None: good.append((T, g))
        boards += 1; total += len(good)
        if lesion:
            if len(good) != 1: bad['U'] += 1
            pass
        if len(good) != 1: bad['U'] += 1
        for T, g in good:
            if g != comp(beta, d, m): bad['CMP'] += 1
            ty = defaultdict(int); f1lev = defaultdict(set); f0lev = defaultdict(set); n0 = n1 = 0
            for t in T:
                if len(t) == 3:
                    if M.sub(t[1], t[0])[2:] == (0, 0):     # 0-triangle: p1 constant
                        n0 += 1; lev = min(v[1] for v in t); f1lev[lev].add(t[0][2:])
                    else:
                        n1 += 1; lev = min(v[2] + v[3] for v in t); f0lev[lev].add(t[0][:2])
                else: ty[pdirs(t)] += 1
            if not set(ty) <= {(0, 90), (60, 150), (30, 60), (90, 120), (30, 120)}: bad['L1'] += 1
            if any(len(s) != 1 for s in f1lev.values()): bad['L2'] += 1
            if any(len(s) != 1 for s in f0lev.values()): bad["L2'"] += 1
            if (n0, n1) != (d*d, m*m): bad['TRI'] += 1
            if ty.get((30, 120), 0): bad['PU'] += 1
            if ty.get((0, 90), 0) != sum(beta): bad['T0'] += 1
            if ty.get((60, 150), 0) != sum(g): bad['T1'] += 1
            # BAND: u0-column squares crossing V_j (p1 edge (0,j)-(0,j+1)) lie at a single level = d - beta'_j
            bconj = [sum(1 for x in beta if x > j) for j in range(m)]
            lev_of = defaultdict(set)
            for t in T:
                if len(t) == 4 and pdirs(t) == (0, 90):
                    e = min(v[3] for v in t); lev_of[e].add(min(v[1] for v in t))
            for j in range(m):
                want = {d - bconj[j]} if bconj[j] else set()
                if lev_of.get(j, set()) != want: bad['BAND'] += 1
    return boards, total, dict(bad)

if __name__ == '__main__':
    N = int(sys.argv[1]); les = len(sys.argv) > 2
    for n in range(2, N+1):
        for d in range(1, n):
            t0 = time.time()
            print(n, d, 'lesion' if les else '', run(n, d, les), '%.1fs' % (time.time()-t0), flush=True)
