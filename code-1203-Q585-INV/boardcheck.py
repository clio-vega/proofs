"""PROVE 2026-12-03 c1, Q585 (INV). Board-level corroboration of SJR (single-journey reversibility) on the census.
For every census board (and random-send descendants), every outer corner x of nest A, both send types
  T=B: A->B along w_A, reversed along d* = u_B;    T=C: A->C along u_A, reversed along d* = w_C,
record: (E2E) the d*-journey from the landing returns to x and restores the tiling; (STEP) each reverse step reproduces
the forward snapshot; (TIE) how often the reverse step had >1 candidate (tie-break used); (P4) a forward intermediate
position is admissibly packed in the source nest A; (MINUS) the -d journey also restores; lesions d-/+90.
Readout journeys (C-flock, orientation -(u_C,w_C), dir S = w_C, as tc.py) are checked the same way with d* = u_A, plus
(MOS) before each readout journey the remaining C cells form an ideal containing the moving cell."""
import sys, copy, cmath, math, random
sys.path.insert(0, '/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0, '/home/clio/projects/proofs/code-1130c2-Q585-ACM')
from common import *
from wake import send, tiling
import migrate as MG
from collections import Counter
random.seed(int(sys.argv[2]) if len(sys.argv) > 2 else 3)
st = Counter()
def ang(v): return round(math.degrees(cmath.phase(unit_dir(v))) % 360, 6)
def corners(S): return [c for c in S if (c[0]+1, c[1]) not in S and (c[0], c[1]+1) not in S]
def admissible(b, X, vs):
    info = b.nest[X]; ij = b.packed_at(info, vs)
    return ij is not None and ij not in info['pos'] and b.is_ideal(set(info['pos']) | {ij})
def cen(b, R): return sum(MG.G.phi(P) for P in b.tiles[R][1])/4
def fwd(b, R, src, d):
    """engine journey with snapshots. returns (X, ij, snaps, Rs) where snaps[j] = tiling before step j."""
    snaps = [tiling(b)]; pos = [cen(b, R)]; inter = []
    for _ in range(2000):
        vs = b.tiles[R][1]
        for X, info in enumerate(b.nest):
            if X == src: continue
            ij = b.packed_at(info, vs)
            if ij is not None and ij not in info['pos'] and b.is_ideal(set(info['pos']) | {ij}):
                info['pos'][ij] = R; return X, ij, snaps, pos, inter
        if len(snaps) > 1: inter.append(admissible(b, src, vs))
        R = b.step(R, d); assert R is not None
        snaps.append(tiling(b)); pos.append(cen(b, R))
    raise RuntimeError
def rev(b, R, src, d, snaps, target):
    """reverse journey from the landing, comparing with forward snapshots; returns flags"""
    m = len(snaps) - 1; stepok = True; ties = 0; early = False
    for k in range(2001):
        vs = b.tiles[R][1]
        for X, info in enumerate(b.nest):
            if X == src: continue
            ij = b.packed_at(info, vs)
            if ij is not None and ij not in info['pos'] and b.is_ideal(set(info['pos']) | {ij}):
                info['pos'][ij] = R
                if k != m: early = True
                return (X, ij) == target and tiling(b) == snaps[0], stepok, ties, early, k == m
        t0 = MG.Global_ties[0]
        try: R = b.step(R, d)
        except RuntimeError: return False, False, ties, early, False
        if R is None: return False, False, ties, early, False
        ties += MG.Global_ties[0] - t0
        if k < m and tiling(b) != snaps[m-k-1]: stepok = False
    return False, False, ties, early, False
def check(tag, L, src, ij, d, dstar, others):
    b = copy.deepcopy(L); t = b.nest[src]['pos'].pop(ij)
    try: X, y, snaps, pos, inter = fwd(b, t, src, d)
    except Exception as ex: st[(tag, 'forward error', type(ex).__name__)] += 1; return
    st[(tag, 'n')] += 1; st[(tag, 'steps')] += len(snaps)-1
    st[(tag, 'P4 intermediate admissible in source', any(inter))] += 1
    # P3: displacement of each step in the quadrant between d and d -/+ 90
    for a, c in zip(pos, pos[1:]):
        z = (c-a)/d; th = math.degrees(cmath.phase(z)) if abs(z) > 1e-9 else 0.0
        st[(tag, 'P3 step angle rel d (deg)', round(th))] += 1
    for name, dv in [('d*', dstar)] + others:
        b2 = copy.deepcopy(b); R = b2.nest[X]['pos'].pop(y)
        ok, stepok, ties, early, mok = rev(b2, R, X, unit_dir(dv), snaps, (src, ij))
        st[(tag, name, 'E2E restores')] += ok
        if name == 'd*':
            st[(tag, 'd*', 'STEP every reverse step = forward snapshot')] += stepok
            st[(tag, 'd*', 'reverse steps with >1 candidate (tie-break used)')] += ties
            st[(tag, 'd*', 'early stop')] += early
neg = lambda v: tuple(-a for a in v)
def rot90(v, sgn):   # +/-90 of a lattice unit: not a lattice unit in general; use complex directions instead
    return v
N = int(sys.argv[1]); first = True
for lam, mu, nt, T0, cc in census(N):
    b0 = mosaic_of(T0, nt)
    if first:
        A, B, C = b0.nest
        print('angles u_A w_A u_B w_B u_C w_C:', [ang(v) for v in (A['u'], A['w'], B['u'], B['w'], C['u'], C['w'])]); first = False
    states = [b0]; b = copy.deepcopy(b0)
    for _ in range(3):
        cs = corners(set(b.nest[0]['pos']))
        if not cs: break
        send(b, random.choice(cs)); states.append(copy.deepcopy(b))
    for L in states:
        A, B, C = L.nest
        for x in corners(set(A['pos'])):
            check('B: A->B w_A, back u_B', L, 0, x, unit_dir(A['w']), B['u'], [('-d', neg(A['w'])), ('lesion w_B', B['w']), ('lesion -u_B', neg(B['u']))])
            check('C: A->C u_A, back w_C', L, 0, x, unit_dir(A['u']), C['w'], [('-d', neg(A['u'])), ('lesion u_C', C['u']), ('lesion -w_C', neg(C['w']))])
        # readout journeys: C-flock orientation -(u_C,w_C), direction S, increasing std order, each journey checked
        Lr = copy.deepcopy(L); u, w = C['u'], C['w']; E_ = neg(u); N_ = neg(w)
        fl = unique_flock(Lr, 2, E_, N_)
        key = {t: (v, box_of(Lr, 2, Lr.tiles[t][1], E_, N_)[0]) for t, v in fl.items()}
        order = sorted(fl, key=lambda t: key[t]); inv = {t: ij for ij, t in Lr.nest[2]['pos'].items()}
        for t in order:
            ij = inv[t]; S = set(Lr.nest[2]['pos'])
            st[('R: readout C->A w_C, back u_A', 'MOS remaining C ideal & moving cell an outer corner', Lr.is_ideal(S) and ij in corners(S))] += 1
            check('R: readout C->A w_C, back u_A', Lr, 2, ij, unit_dir(N_ and neg(N_)), A['u'], [('-d', N_), ('lesion w_A', A['w'])])
            Lr.nest[2]['pos'].pop(ij); Lr.journey(t, 2, unit_dir(neg(N_)))
for k in sorted(st, key=str): print(st[k], k)
