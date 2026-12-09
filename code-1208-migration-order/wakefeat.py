"""What distinguishes the disjoint-wake pairs?  Attacking gap (L).

Purbhoo's Wake Crossing Lemma is stated in terms of the MIDLINE of a: the line dividing its
upper from its lower wake, parallel to the direction of migration.  For an adjacent pair the
lemma's "intact" hypothesis is automatic, so the lemma applies and gives: if b begins ABOVE
a's midline then b never crosses it.  This script measures the signed perpendicular offset of
b's start from a's midline and cross-tabulates it against wake disjointness, the nest-A
geometry of the pair, and the FLOCK/SOP status of the two orders.
"""
import sys, copy, itertools, math
from collections import Counter, defaultdict
sys.path.insert(0, '/home/clio/projects/proofs/code-1207-Q602b')
from boards import all_boards
from eng import *
from flock import box_of, induced, unit_dir, is_lr
from migrate import Board, G
from allorders import unique_flock, board_sig
from verify import std_pres
from wakegeom import send


def ctr(b, t):
    """centre of tile t in the plane, as a complex number."""
    vs = b.tiles[t][1]
    return sum(G.phi(P) for P in vs) / len(vs)


def run(maxsize, rows=4, maxflock=6):
    st = Counter(); tab = defaultdict(Counter); rows_ = []
    for bidx, (lam, mu, nu, M0) in enumerate(all_boards(maxsize, rows)):
        E, N = M0.nest[0]['u'], M0.nest[0]['w']
        d = unit_dir(N)
        flock = unique_flock(copy.deepcopy(M0), 0, E, N)
        if len(flock) > maxflock: continue
        bx = {t: box_of(M0, 0, M0.tiles[t][1], E, N) for t in flock}

        def walk(P, remaining):
            cells = {tt: ij for ij, tt in P.nest[0]['pos'].items()}
            ok = [t for t in remaining
                  if Board.is_ideal(set(P.nest[0]['pos']) - {cells[t]})]
            for a, b_ in itertools.combinations(sorted(ok), 2):
                ra = send(P, a, 0, d); rb = send(P, b_, 0, d)
                if ra is None or rb is None: continue
                if send(ra[0], b_, 0, d) is None or send(rb[0], a, 0, d) is None: continue
                disj = not (ra[3] & rb[3])
                # CANONICAL LABELLING.  Disjointness is symmetric in the pair, but the signed
                # offset is ANTISYMMETRIC, so labelling by tile id makes the sign meaningless.
                # Label by the STANDARD ORDER: hi = the <_f-larger (the one Purbhoo sends
                # FIRST), lo = the smaller.  Standard order = (value, column), decreasing.
                ka = (flock[a], bx[a][0]); kb = (flock[b_], bx[b_][0])
                hi, lo = (a, b_) if ka > kb else (b_, a)
                # signed perpendicular offset of the SMALLER from the LARGER's midline
                off = ((ctr(P, lo) - ctr(P, hi)) / d).imag
                offtid = ((ctr(P, b_) - ctr(P, a)) / d).imag
                tab['sign of offset, TILE-ID labelling (ill-posed, for contrast)'][
                    ('above' if offtid > 1e-9 else 'below' if offtid < -1e-9 else 'on',
                     'disj' if disj else 'int')] += 1
                # along-direction offset too
                alo = ((ctr(P, b_) - ctr(P, a)) / d).real
                ca, cb = bx[a], bx[b_]
                st['pairs'] += 1
                st['  disjoint'] += disj
                tab['sign of offset of <_f-SMALLER from <_f-LARGER midline'][
                    ('above' if off > 1e-9 else 'below' if off < -1e-9 else 'on',
                     'disj' if disj else 'int')] += 1
                tab['|perp offset| rounded'][(round(abs(off), 2), 'disj' if disj else 'int')] += 1
                tab['nest-A column gap |i_a - i_b|'][
                    (abs(ca[0]-cb[0]), 'disj' if disj else 'int')] += 1
                tab['nest-A row gap |j_a - j_b|'][
                    (abs(ca[1]-cb[1]), 'disj' if disj else 'int')] += 1
                tab['f-value gap |f(a)-f(b)|'][
                    (abs(flock[a]-flock[b_]), 'disj' if disj else 'int')] += 1
                rows_.append((disj, round(off, 3), round(alo, 3), ca, cb,
                              flock[a], flock[b_], len(ra[3] & rb[3])))
            for t in ok:
                nb = send(P, t, 0, d)
                if nb is not None: walk(nb[0], remaining - {t})
        walk(M0, set(flock))
    return st, tab, rows_


if __name__ == '__main__':
    ms = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    mf = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    st, tab, rows_ = run(ms, 4, mf)
    print('### SCOPE maxsize=%d maxflock=%d  reproduce: python3 wakefeat.py %d %d'
          % (ms, mf, ms, mf))
    for k in sorted(st): print('  %-50s %d' % (k, st[k]))
    for name in tab:
        print('\n--- %s ---' % name)
        keys = sorted({k[0] for k in tab[name]}, key=lambda x: (str(type(x)), x))
        print('    %-12s %8s %8s   %s' % ('value', 'disjoint', 'intersect', 'SEPARATES?'))
        for v in keys:
            dj = tab[name][(v, 'disj')]; it = tab[name][(v, 'int')]
            print('    %-12s %8d %8d   %s' % (v, dj, it,
                  'yes' if (dj == 0) != (it == 0) else 'no'))
