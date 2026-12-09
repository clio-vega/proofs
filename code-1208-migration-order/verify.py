"""Verification of Theorem A and the standard-order analysis.

(V1) Thm A's strong consequence: the final mosaic depends ONLY on gamma = the shape of
     nest C of M (Lemma 2.6 with the empty nest permuted to A).  Group all boards by
     their nest-C cell set and check the final tilings coincide ACROSS boards.
(V2) nest B of the final mosaic is the complement of nest C (Lemma 2.6's second clause).
(V3) The MATCHING d -> d'.  Purbhoo Thm 1 (l.604) says it preserves the standard order.
     Since f'(d') = f(d), the value part of  X <_f Y  is automatic, so the clause reduces
     to: within each f-value class, the matching preserves the west-to-east order.
     Question: does the VARIANT order's matching satisfy it too?  If yes, Theorem 1's
     stated clause does not pin f' down -- the procedure does.
(V4) Lemma 2.6 itself, checked in the engine: how many distinct mosaics with nest A empty
     occur, per nest-C shape?
"""
import sys, copy, itertools
from collections import Counter, defaultdict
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
    out = {}; dst = None; match = {}
    for t in order:
        cell = inv[t]
        if not Board.is_ideal(set(b.nest[0]['pos']) - {cell}): return None
        del b.nest[0]['pos'][cell]
        try: R, X, ij, st = b.journey(t, 0, d)
        except RuntimeError: return None
        if dst is not None and dst != X: return None
        dst = X; out[R] = flock[t]; match[t] = R
    E2, N2, ang = induced(b, dst, E, N)
    boxes = {box_of(b, dst, b.tiles[R][1], E2, N2): v for R, v in out.items()}
    mbox = {bx[t]: box_of(b, dst, b.tiles[R][1], E2, N2) for t, R in match.items()}
    return dict(board=b,
                TILING=tuple(sorted((k, tuple(sorted(vs))) for k, vs in b.tiles.values())),
                NESTB=tuple(sorted(b.nest[1]['pos'])),
                NESTA=tuple(sorted(b.nest[0]['pos'])),
                boxes=boxes, match=mbox, lr=is_lr(boxes), frame=(E2, N2))


def std_pres(match, gA, wcoord=0):
    """does the matching preserve the west-to-east order inside each f-value class?
    wcoord picks which induced-frame coordinate counts as 'west-to-east' (0 = along E)."""
    byval = defaultdict(list)
    for c, v in gA.items(): byval[v].append(c)
    for v, cs in byval.items():
        cs = sorted(cs, key=lambda c: c[0])          # A-frame west-to-east
        img = [match[c] for c in cs]
        if any(img[i][wcoord] > img[i+1][wcoord] for i in range(len(img)-1)):
            return False
    return True


def main(maxsize=3, rows=4, maxflock=5):
    bygamma = defaultdict(set)         # nest-C cells -> {final TILING}
    gammaB = defaultdict(set)          # nest-C cells -> {final NESTB}
    emptyA = defaultdict(set)
    st = Counter(); sp = []
    for lam, mu, nu, M0 in all_boards(maxsize, rows):
        E, N = M0.nest[0]['u'], M0.nest[0]['w']
        flock = unique_flock(copy.deepcopy(M0), 0, E, N)
        if len(flock) > maxflock: continue
        bx = {t: box_of(M0, 0, M0.tiles[t][1], E, N) for t in flock}
        gA = {bx[t]: flock[t] for t in flock}
        stdorder = tuple(reversed(sorted(flock, key=lambda t: (flock[t], bx[t][0]))))
        C = tuple(sorted(M0.nest[2]['pos']))
        for perm in itertools.permutations(sorted(flock)):
            r = run_order(M0, perm, flock, bx, E, N)
            if r is None: continue
            st['legal orders'] += 1
            st['nest A empty afterwards'] += (r['NESTA'] == ())
            bygamma[C].add(r['TILING']); gammaB[C].add(r['NESTB']); emptyA[C].add(r['TILING'])
            if r['lr']:
                ok0 = std_pres(r['match'], gA, 0); ok1 = std_pres(r['match'], gA, 1)
                st['flock orders'] += 1
                st['  matching std-order-preserving (coord 0)'] += ok0
                st['  matching std-order-preserving (coord 1)'] += ok1
                if perm == stdorder:
                    st['  PURBHOO order: std-preserving c0/c1'] += ok0
                    st['  PURBHOO order: std-preserving c1'] += ok1
                else:
                    sp.append(((lam, mu, nu), ok0, ok1))
                    st['  VARIANT flock order: std-preserving c0'] += ok0
                    st['  VARIANT flock order: std-preserving c1'] += ok1
    print('--- V1: final TILING depends only on gamma = nest C ---')
    print('    distinct nest-C shapes: %d' % len(bygamma))
    bad = {k: v for k, v in bygamma.items() if len(v) != 1}
    print('    nest-C shapes with >1 final tiling: %d  %s'
          % (len(bad), 'ALL UNIQUE' if not bad else list(bad.values())[:1]))
    print('--- V2: final nest B is determined by gamma ---')
    badB = {k: v for k, v in gammaB.items() if len(v) != 1}
    print('    nest-C shapes with >1 final nest B: %d' % len(badB))
    for k in sorted(bygamma)[:4]:
        nb = list(gammaB[k])[0]
        print('    |C|=%2d -> |nest B final| = %d   (|C| + |B_final| = %d)'
              % (len(k), len(nb), len(k) + len(nb)))
    print('--- V3/V4 counters ---')
    for k in sorted(st): print('   %-46s %d' % (k, st[k]))
    print('--- variant flock orders and their std-preservation ---')
    for x in sp: print('   %s  coord0=%s coord1=%s' % x)


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 3, 4,
         int(sys.argv[2]) if len(sys.argv) > 2 else 5)
