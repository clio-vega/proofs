"""MAIN CENSUS.  For every board and EVERY legal sending order of nest A's flock into
nest B, record which features of the outcome are order-independent and which are not.

Features, from coarsest to finest:
  TILING   the multiset of tiles of the final mosaic (the mosaic up to nothing: exact)
  NESTB    the set of nest-B cells of the final mosaic
  CELLS    the set of LANDING cells of the migrated rhombi, in the induced frame
  FRAME    the induced orientation (E',N') of the landing nest
  READOUT  the filling f'(d') = f(d), i.e. CELLS plus the matching d -> d'
Legal = every sent cell is an outer corner of the current nest-A ideal.
FLOCK    = the readout is an LR-tableau in the induced frame (`is_lr`).
STD      = the order is Purbhoo's: decreasing in his standard order
           (l.335: X <_f Y iff f(X)<f(Y), or f(X)=f(Y) and X west of Y), i.e. decreasing
           in (value, column).  North migration => largest to smallest (l.560-563).
"""
import sys, copy, itertools
from collections import Counter
sys.path.insert(0, '/home/clio/projects/proofs/code-1207-Q602b')
from boards import all_boards
from eng import *
from flock import box_of, induced, unit_dir, is_lr
import migrate as MIG
from migrate import Board
from allorders import unique_flock


def run_order(M0, order, flock, bx, E, N, direction='N'):
    b = copy.deepcopy(M0)
    dvec = {'E': E, 'N': N, 'W': tuple(-a for a in E), 'S': tuple(-a for a in N)}[direction]
    d = unit_dir(dvec)
    inv = {t: ij for ij, t in b.nest[0]['pos'].items()}
    t0, t1 = MIG.Global_ties[0], MIG.Global_ties[1]
    out = {}; dst = None
    for t in order:
        cell = inv[t]
        if not Board.is_ideal(set(b.nest[0]['pos']) - {cell}): return None
        del b.nest[0]['pos'][cell]
        try:
            R, X, ij, st = b.journey(t, 0, d)
        except RuntimeError:
            return None
        if dst is not None and dst != X: return None
        dst = X; out[R] = flock[t]
    E2, N2, ang = induced(b, dst, E, N)
    boxes = {box_of(b, dst, b.tiles[R][1], E2, N2): v for R, v in out.items()}
    return dict(
        TILING=tuple(sorted((kind, tuple(sorted(vs))) for kind, vs in b.tiles.values())),
        NESTB=tuple(sorted(b.nest[1]['pos'])),
        CELLS=tuple(sorted(boxes)),
        FRAME=(E2, N2),
        READOUT=tuple(sorted(boxes.items())),
        dst=dst, lr=is_lr(boxes),
        ties=MIG.Global_ties[0] - t0, unres=MIG.Global_ties[1] - t1)


def run(maxsize, rows=4, maxflock=6, verbose=1):
    st = Counter(); bad = []
    FEATS = ('TILING', 'NESTB', 'CELLS', 'FRAME', 'READOUT')
    for lam, mu, nu, M0 in all_boards(maxsize, rows):
        E, N = M0.nest[0]['u'], M0.nest[0]['w']
        flock = unique_flock(copy.deepcopy(M0), 0, E, N)
        if len(flock) > maxflock: st['skipped'] += 1; continue
        bx = {t: box_of(M0, 0, M0.tiles[t][1], E, N) for t in flock}
        stdorder = tuple(reversed(sorted(flock, key=lambda t: (flock[t], bx[t][0]))))
        rs = []
        for perm in itertools.permutations(sorted(flock)):
            r = run_order(M0, perm, flock, bx, E, N)
            st['orders enumerated'] += 1
            if r is None: continue
            r['std'] = (perm == stdorder)
            rs.append(r)
        if not rs: st['boards with no legal order'] += 1; continue
        st['boards'] += 1
        st['legal orders'] += len(rs)
        st['legal orders needing a tie-break'] += sum(1 for r in rs if r['ties'])
        st['legal orders with unresolved ties'] += sum(1 for r in rs if r['unres'])
        st['std orders found (expect 1/board)'] += sum(1 for r in rs if r['std'])
        st['std order is a flock'] += sum(1 for r in rs if r['std'] and r['lr'])
        st['legal orders that are flocks'] += sum(1 for r in rs if r['lr'])
        for f in FEATS:
            st['%s invariant over ALL legal' % f] += (len({r[f] for r in rs}) == 1)
            fl = [r for r in rs if r['lr']]
            st['%s invariant over FLOCK orders' % f] += (len({r[f] for r in fl}) == 1)
        st['flock-order count %d' % len([r for r in rs if r['lr']])] += 1
        st['legal-order count %d' % len(rs)] += 1
        fl = [r for r in rs if r['lr']]
        if len({r['READOUT'] for r in fl}) > 1:
            bad.append((lam, mu, nu, len(rs), len(fl),
                        sorted({r['READOUT'] for r in fl}),
                        {bx[t]: flock[t] for t in flock},
                        len({r['TILING'] for r in fl}),
                        [r['std'] for r in fl]))
    return st, bad


if __name__ == '__main__':
    ms = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    mf = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    st, bad = run(ms, 4, mf)
    print('### maxsize=%d maxflock=%d' % (ms, mf))
    for k in sorted(st): print('  %-50s %d' % (k, st[k]))
    print('\n### READOUT DIVERGES among flock-producing orders: %d boards' % len(bad))
    for x in bad:
        print('   lam=%s mu=%s nu=%s  legal=%d flock=%d  distinct tilings among them=%d  std flags=%s'
              % (x[0], x[1], x[2], x[3], x[4], x[7], x[8]))
        print('      flock gA = %s' % x[6])
        for ro in x[5]: print('      readout %s' % (ro,))
