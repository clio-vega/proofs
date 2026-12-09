"""Harden the divergent witness against the three artifact hazards:
 (H1) the engine's TIE-BREAK (`tie-break-interpretation`, trust=computed) -- if a journey
      of the divergent order needs it, the counterexample rests on an interpretation
      below my proof boundary;
 (H2) the INDUCED FRAME -- if the two orders end on boards with different induced
      orientations, comparing the two readouts is a frame mismatch
      (`a-measured-asymmetry-can-be-a-frame-artifact`, 12-07 c2, cost a whole finding);
 (H3) the LANDING CELL SET -- is the divergence in the cells or only in the labels?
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


def run_order(M0, order, E, N, direction='N'):
    b = copy.deepcopy(M0)
    dvec = {'E': E, 'N': N, 'W': tuple(-a for a in E), 'S': tuple(-a for a in N)}[direction]
    d = unit_dir(dvec)
    flock = unique_flock(copy.deepcopy(M0), 0, E, N)
    inv = {t: ij for ij, t in b.nest[0]['pos'].items()}
    MIG.Global_ties[0] = 0; MIG.Global_ties[1] = 0
    out = {}; dst = None; nsteps = Counter()
    for t in order:
        cell = inv[t]
        if not Board.is_ideal(set(b.nest[0]['pos']) - {cell}):
            return None, 'illegal'
        del b.nest[0]['pos'][cell]
        R, X, ij, st = b.journey(t, 0, d); nsteps += st
        if dst is not None and dst != X: return None, 'two destinations'
        dst = X; out[R] = flock[t]
    E2, N2, ang = induced(b, dst, E, N)
    boxes = {box_of(b, dst, b.tiles[R][1], E2, N2): v for R, v in out.items()}
    nestB = tuple(sorted(b.nest[1]['pos']))
    return dict(dst=dst, frame=(E2, N2), angle=round(ang, 9), boxes=boxes,
                cells=tuple(sorted(boxes)), nestB=nestB, steps=dict(nsteps),
                ties=(MIG.Global_ties[0], MIG.Global_ties[1]),
                tiles=tuple(sorted(tuple(sorted(vs)) for _, vs in b.tiles.values()))), None


def ballot_word(T):
    rows = sorted({r for _, r in T}, reverse=True)
    return [T[(c, r)] for r in rows for c in sorted(c for c, rr in T if rr == r)]


TARGET = ((2,1), (2,1), (3,2,1))
for lam, mu, nu, M0 in all_boards(3, 4):
    if (lam, mu, nu) != TARGET: continue
    E, N = M0.nest[0]['u'], M0.nest[0]['w']
    flock = unique_flock(copy.deepcopy(M0), 0, E, N)
    bx = {t: box_of(M0, 0, M0.tiles[t][1], E, N) for t in flock}
    inv = {t: ij for ij, t in M0.nest[0]['pos'].items()}
    print('lam=%s  mu=%s  nu=%s' % (lam, mu, nu))
    print('flock in nest A (box=(col,row) in the A-frame):')
    for t in sorted(flock, key=lambda t: (flock[t], bx[t][0])):
        print('   box %-7s value %d   (engine cell %s)' % (bx[t], flock[t], inv[t]))
    # Purbhoo's standard order, l.335-336: X <_f Y iff f(X)<f(Y), or f(X)=f(Y) and X west of Y
    std = sorted(flock, key=lambda t: (flock[t], bx[t][0]))
    print('Purbhoo standard order (ascending):', [bx[t] for t in std])
    print('migration order (north => largest to smallest):', [bx[t] for t in reversed(std)])
    print()
    res = []
    for perm in itertools.permutations(sorted(flock)):
        r, why = run_order(M0, perm, E, N)
        if r is None: continue
        is_std = list(perm) == list(reversed(std))
        res.append((perm, r, is_std))
    for perm, r, is_std in res:
        print('%s order  cells sent (A-boxes): %s' %
              ('PURBHOO' if is_std else 'variant', [bx[t] for t in perm]))
        print('    dst nest      : %d' % r['dst'])
        print('    induced frame : %s  angle=%s' % (r['frame'], r['angle']))
        print('    landing cells : %s' % (r['cells'],))
        print('    readout       : %s' % sorted(r['boxes'].items()))
        print('    reading word  : %s   is_lr: %s' % (ballot_word(r['boxes']), is_lr(r['boxes'])))
        print('    engine ties   : needed=%d unresolved=%d    steps=%s'
              % (r['ties'][0], r['ties'][1], r['steps']))
        print('    nest B cells  : %s' % (r['nestB'],))
    print()
    print('--- HAZARD CHECKS ---')
    print('H1 tie-break used anywhere : %s' % any(r['ties'][0] for _, r, _ in res))
    print('H2 induced frames all equal: %s  (frames: %s)'
          % (len({r['frame'] for _, r, _ in res}) == 1, {r['frame'] for _, r, _ in res}))
    print('H2 induced angles all equal: %s' % (len({r['angle'] for _, r, _ in res}) == 1))
    print('H3 landing CELL SETS equal : %s' % (len({r['cells'] for _, r, _ in res}) == 1))
    print('   readouts equal          : %s' % (len({tuple(sorted(r['boxes'].items())) for _, r, _ in res}) == 1))
    print('   final TILINGS equal     : %s' % (len({r['tiles'] for _, r, _ in res}) == 1))
    break
