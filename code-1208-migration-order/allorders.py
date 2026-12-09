"""MAIN THEOREM, COMPUTE phase: migrate nest A's whole flock into nest B in EVERY legal
order and compare (a) the final board, (b) the readout.

A *legal* order is one in which the cell sent at each step is an outer corner of the
current nest-A ideal, so the remaining nest-A cells stay an ideal.  (The engine's
`migrate_flock` does not enforce this -- its assert is `... or True`, a no-op -- so I
enforce it here.)  The engine's own order is `sorted by (value, column)` = ACM's
standard order (AZCOMA.tex l.4664).
"""
import sys, copy, itertools
from collections import Counter
sys.path.insert(0, '/home/clio/projects/proofs/code-1207-Q602b')
from boards import all_boards
from eng import *
from flock import box_of, induced, unit_dir
from flock import lr_tableaux
from collections import Counter as _C


def unique_flock(b, X, E, N):
    """verbatim from code-1112c2-Q585/cor32b.py l.6 (that module has import-time side
    effects, so the five lines are copied rather than imported)."""
    pos = b.nest[X]['pos']
    bx = {box_of(b, X, b.tiles[t][1], E, N): t for t in pos.values()}
    sh = tuple(sorted(_C(r for _, r in bx).values(), reverse=True))
    L = lr_tableaux(set(bx), sh); assert len(L) == 1
    return {bx[k]: v for k, v in L[0].items()}
from migrate import Board


def board_sig(b):
    """an order-independent signature of a board: the tile multiset + the three nests."""
    tiles = tuple(sorted((k, tuple(sorted(vs))) for k, (k2, vs) in
                         ((t, b.tiles[t]) for t in b.tiles)))
    nests = tuple(tuple(sorted((ij, b.tiles[t][1]) for ij, t in b.nest[X]['pos'].items()))
                  for X in range(3))
    return (tuple(sorted(tuple(sorted(vs)) for _, vs in b.tiles.values())), nests)


def migrate_in_order(M0, order, E, N, direction='N'):
    """Run the flock migration of nest A in the given tile order.  Returns
    (ok, dst, boxes, final_sig, reason)."""
    b = copy.deepcopy(M0)
    dvec = {'E': E, 'N': N, 'W': tuple(-a for a in E), 'S': tuple(-a for a in N)}[direction]
    d = unit_dir(dvec)
    flock = unique_flock(copy.deepcopy(M0), 0, E, N)
    inv = {t: ij for ij, t in b.nest[0]['pos'].items()}
    out = {}; dst = None
    for t in order:
        cell = inv[t]
        rest = set(b.nest[0]['pos']) - {cell}
        if not Board.is_ideal(rest):
            return False, None, None, None, 'illegal: %s is not an outer corner' % (cell,)
        del b.nest[0]['pos'][cell]
        try:
            R, X, ij, st = b.journey(t, 0, d)
        except RuntimeError as e:
            return False, None, None, None, 'journey failed: %s' % e
        if dst is not None and dst != X:
            return False, None, None, None, 'Prop 3.1 violated (two destinations)'
        dst = X; out[R] = flock[t]
    E2, N2, ang = induced(b, dst, E, N)
    boxes = {box_of(b, dst, b.tiles[R][1], E2, N2): v for R, v in out.items()}
    return True, dst, tuple(sorted(boxes.items())), board_sig(b), None


def run(maxsize, rows=4, maxflock=6, verbose=0):
    st = Counter(); bad = []
    for lam, mu, nu, M0 in all_boards(maxsize, rows):
        E, N = M0.nest[0]['u'], M0.nest[0]['w']
        flock = unique_flock(copy.deepcopy(M0), 0, E, N)
        m = len(flock)
        if m > maxflock: st['skipped (flock too big)'] += 1; continue
        tiles = sorted(flock)
        res = {}
        nlegal = 0
        for perm in itertools.permutations(tiles):
            ok, dst, boxes, sig, reason = migrate_in_order(M0, perm, E, N)
            st['orders tried'] += 1
            if not ok:
                st['illegal/failed: ' + reason.split(':')[0]] += 1
                continue
            nlegal += 1
            res.setdefault((dst, boxes), set()).add(sig)
        st['boards'] += 1
        st['legal orders'] += nlegal
        st['flock size %d' % m] += 1
        distinct_readout = len(res)
        distinct_board = len({s for v in res.values() for s in v})
        st['readout unique'] += (distinct_readout == 1)
        st['board unique'] += (distinct_board == 1)
        st['legal order count = %d (f^theta?)' % nlegal] += 1
        if distinct_readout != 1:
            bad.append((lam, mu, nu, m, nlegal, distinct_readout, distinct_board,
                        sorted(res)))
    return st, bad


if __name__ == '__main__':
    ms = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    st, bad = run(ms, rows=4, maxflock=int(sys.argv[2]) if len(sys.argv) > 2 else 6)
    for k in sorted(st): print('  %-44s %d' % (k, st[k]))
    print('\nREADOUT NOT UNIQUE on %d boards' % len(bad))
    for x in bad[:5]:
        print('   lam=%s mu=%s nu=%s flock=%d legal=%d readouts=%d boards=%d'
              % (x[0], x[1], x[2], x[3], x[4], x[5], x[6]))
        for dst, boxes in x[7]:
            print('      dst=%s  readout=%s' % (dst, boxes))
