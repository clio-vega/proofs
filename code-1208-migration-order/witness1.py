"""Smallest divergent witness, examined cell by cell."""
import sys, copy, itertools
sys.path.insert(0, '/home/clio/projects/proofs/code-1207-Q602b')
from boards import all_boards
from eng import *
from flock import box_of, induced, unit_dir, lr_tableaux
from migrate import Board
from allorders import unique_flock, migrate_in_order

TARGET = ((2,1), (1,), (3,1))
for lam, mu, nu, M0 in all_boards(3, 4):
    if (lam, mu, nu) != TARGET: continue
    E, N = M0.nest[0]['u'], M0.nest[0]['w']
    flock = unique_flock(copy.deepcopy(M0), 0, E, N)
    inv = {t: ij for ij, t in M0.nest[0]['pos'].items()}
    bx = {t: box_of(M0, 0, M0.tiles[t][1], E, N) for t in flock}
    print('lam=%s mu=%s nu=%s' % (lam, mu, nu))
    print('nest A cells (engine (i,j)) -> box in A-frame -> flock value:')
    for t in sorted(flock):
        print('   tile %-4s cell %-8s box %-8s value %d' % (t, inv[t], bx[t], flock[t]))
    print('nest A ideal:', sorted(M0.nest[0]['pos']))
    print('nest B ideal (before):', sorted(M0.nest[1]['pos']))
    print('nest C ideal (before):', sorted(M0.nest[2]['pos']))
    print()
    for perm in itertools.permutations(sorted(flock)):
        ok, dst, boxes, sig, reason = migrate_in_order(M0, perm, E, N)
        cells = [inv[t] for t in perm]
        vals  = [flock[t] for t in perm]
        bxs   = [bx[t] for t in perm]
        tag = 'LEGAL  ' if ok else 'illegal'
        print('%s order cells=%s values=%s A-boxes=%s' % (tag, cells, vals, bxs))
        if ok:
            d = dict(boxes)
            print('        readout: %s' % sorted(d.items()))
            # LR / semistandard test in the induced frame, using the engine's own predicate
            cellset = set(d)
            sh = tuple(sorted(__import__('collections').Counter(r for _, r in cellset).values(),
                              reverse=True))
            L = lr_tableaux(cellset, sh)
            print('        lr_tableaux on those boxes: %d solutions; readout is LR: %s'
                  % (len(L), any(T == d for T in L)))
        else:
            print('        -> %s' % reason)
    break
