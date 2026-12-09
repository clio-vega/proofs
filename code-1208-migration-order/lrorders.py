"""Which legal orders produce a FLOCK (an LR filling), and is the readout unique among
those?  Also: is the good set exactly the reverse-standard orders?

An order is
  LEGAL     : every sent cell is an outer corner of the current nest-A ideal;
  COMPLETES : every journey terminates and all tiles land in one nest;
  FLOCK     : the resulting nest-B filling is an LR tableau in the induced frame
              (tested with the engine's own `lr_tableaux`);
  REVSTD    : the sequence of sent cells is a reverse standard order of the flock g,
              i.e. reading the cells in reverse gives a standardisation of g
              (ACM AZCOMA.tex l.4664 / subsec:standard: numerical order, equal entries
              left-before-right).
"""
import sys, copy, itertools
from collections import Counter
sys.path.insert(0, '/home/clio/projects/proofs/code-1207-Q602b')
from boards import all_boards
from eng import *
from flock import box_of, is_lr, content as lr_content
from allorders import unique_flock, migrate_in_order


def is_lr_filling(boxes):
    """`is_lr` from code-1112c2-Q585/flock.py l.22, applied to the boxes in the INDUCED
    frame -- which is where Purbhoo's Thm 1 puts the LR condition (12-07 c2:
    `Q602b-readout-frame-identification`).  Calibrated below on the engine's own order."""
    return is_lr(dict(boxes))


def revstd_orders(gA):
    """gA: dict A-box (i,j) -> value, with i = column, j = row.  Return the set of cell
    sequences that are REVERSE standard orders: the reverse sequence visits cells in
    increasing (value, column) order, i.e. the sequence is decreasing in (value, column)."""
    cells = sorted(gA, key=lambda c: (gA[c], c[0]))
    return {tuple(reversed(cells))}


def run(maxsize, rows=4, maxflock=6):
    st = Counter(); odd = []
    for lam, mu, nu, M0 in all_boards(maxsize, rows):
        E, N = M0.nest[0]['u'], M0.nest[0]['w']
        M0c = copy.deepcopy(M0)
        flock = unique_flock(M0c, 0, E, N)
        if len(flock) > maxflock: continue
        inv = {t: ij for ij, t in M0.nest[0]['pos'].items()}
        bx  = {t: box_of(M0, 0, M0.tiles[t][1], E, N) for t in flock}
        gA  = {bx[t]: flock[t] for t in flock}          # A-frame filling
        rs  = revstd_orders(gA)
        st['boards'] += 1
        legal = []; good = []
        for perm in itertools.permutations(sorted(flock)):
            ok, dst, boxes, sig, reason = migrate_in_order(M0, perm, E, N)
            if not ok: continue
            cellseq = tuple(bx[t] for t in perm)
            legal.append((cellseq, boxes))
            st['legal orders'] += 1
            lrq = is_lr_filling(boxes)
            st['legal & flock'] += lrq
            inrs = cellseq in rs
            st['legal & revstd'] += inrs
            st['revstd => flock'] += (not inrs) or lrq
            st['flock => revstd'] += (not lrq) or inrs
            if lrq: good.append((cellseq, boxes))
        ro_all  = {b for _, b in legal}
        ro_good = {b for _, b in good}
        st['>=1 good order'] += (len(good) > 0)
        st['readout unique among ALL legal'] += (len(ro_all) == 1)
        st['readout unique among FLOCK orders'] += (len(ro_good) == 1)
        st['#legal=%d #good=%d' % (len(legal), len(good))] += 1
        if len(ro_good) != 1:
            odd.append((lam, mu, nu, len(legal), len(good), sorted(ro_good), gA))
    return st, odd


if __name__ == '__main__':
    ms = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    mf = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    st, odd = run(ms, 4, mf)
    for k in sorted(st): print('  %-44s %d' % (k, st[k]))
    print('\nreadout NOT unique among flock orders: %d boards' % len(odd))
    for x in odd[:6]:
        print('   lam=%s mu=%s nu=%s legal=%d good=%d gA=%s' % (x[0],x[1],x[2],x[3],x[4],x[6]))
        for b in x[5]: print('      %s' % (b,))
