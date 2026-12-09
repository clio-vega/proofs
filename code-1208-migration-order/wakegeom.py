"""Wakes, and the mechanism of the pure B/B two-send diamond.

Purbhoo l.714-722: "the set of tiles (triangles and squares) that are displaced by this
journey form a path from the initial position of <> to the final position <>'.  We call the
set of all these tiles the WAKE of <>."  l.746 Wake Crossing Lemma: if <> travels before
<>~ and the upper wake of <> is intact for <>~ and <>~ begins above the midline of <>, then
<>~ does not cross the midline.

For two ADJACENT sends nothing travels in between, so "intact" is automatic and the lemma
always applies.  This script measures the wake geometry: send a alone from board P, send b
alone from board P, and ask whether the two wakes are DISJOINT.  Conjecture: disjoint wakes
<=> the two sends commute (same board AND same landing cells).
"""
import sys, copy, itertools
from collections import Counter, defaultdict
sys.path.insert(0, '/home/clio/projects/proofs/code-1207-Q602b')
from boards import all_boards
from eng import *
from flock import box_of, induced, unit_dir, is_lr
from migrate import Board
from allorders import unique_flock, board_sig
from verify import std_pres


def snap(b):
    """the multiset of tile positions, as a Counter of (kind, sorted vertex tuple)."""
    return Counter((k, tuple(sorted(vs))) for k, vs in b.tiles.values())


def journey_wake(b, t, src, d):
    """run one journey, returning (newtid, dstnest, cell, wake) where wake is the set of
    tile positions displaced at any step (pre- or post-rotation), excluding none."""
    wake = set(); R = t
    before = snap(b)
    for _ in range(2000):
        vs = b.tiles[R][1]
        for X, info in enumerate(b.nest):
            if X == src: continue
            ij = b.packed_at(info, vs)
            if ij is not None and ij not in info['pos'] and Board.is_ideal(set(info['pos']) | {ij}):
                info['pos'][ij] = R
                return R, X, ij, wake
        s0 = snap(b)
        R2 = b.step(R, d)
        if R2 is None: raise RuntimeError('stuck')
        s1 = snap(b)
        for key in (s0 - s1): wake.add(key)
        for key in (s1 - s0): wake.add(key)
        R = R2
    raise RuntimeError('too long')


def send(P, t, src, d):
    """send tile t from a COPY of P; return (board, dst, cell, wake) or None if illegal."""
    b = copy.deepcopy(P)
    inv = {tt: ij for ij, tt in b.nest[src]['pos'].items()}
    cell = inv[t]
    if not Board.is_ideal(set(b.nest[src]['pos']) - {cell}): return None
    del b.nest[src]['pos'][cell]
    try: R, X, ij, wk = journey_wake(b, t, src, d)
    except RuntimeError: return None
    return b, X, ij, wk, R


def run(maxsize, rows=4, maxflock=6):
    st = Counter(); wit = defaultdict(list)
    for bidx, (lam, mu, nu, M0) in enumerate(all_boards(maxsize, rows)):
        E, N = M0.nest[0]['u'], M0.nest[0]['w']
        d = unit_dir(N)
        flock = unique_flock(copy.deepcopy(M0), 0, E, N)
        if len(flock) > maxflock: continue
        bx = {t: box_of(M0, 0, M0.tiles[t][1], E, N) for t in flock}
        gA = {bx[t]: flock[t] for t in flock}
        # enumerate every reachable prefix board, then every unordered pair of legal next sends
        def walk(P, remaining, prefix):
            cells = {tt: ij for ij, tt in P.nest[0]['pos'].items()}
            ok = [t for t in remaining
                  if Board.is_ideal(set(P.nest[0]['pos']) - {cells[t]})]
            for a, b_ in itertools.combinations(sorted(ok), 2):
                ra = send(P, a, 0, d); rb = send(P, b_, 0, d)
                if ra is None or rb is None: continue
                # a then b
                r2 = send(ra[0], b_, 0, d)
                r3 = send(rb[0], a, 0, d)
                if r2 is None or r3 is None: continue
                st['prefix-pairs (both orders legal)'] += 1
                disj = not (ra[3] & rb[3])
                commute = (board_sig(r2[0]) == board_sig(r3[0]) and
                           ra[2] == r3[2] and rb[2] == r2[2])
                st['  wakes DISJOINT'] += disj
                st['  sends COMMUTE (same board + same landing cells)'] += commute
                st['  disjoint & commute'] += (disj and commute)
                st['  disjoint & NOT commute'] += (disj and not commute)
                st['  NOT disjoint & commute'] += ((not disj) and commute)
                st['  NOT disjoint & NOT commute'] += (not disj and not commute)
                if disj != commute:
                    wit['mismatch'].append((lam, mu, nu, bidx, prefix, a, b_,
                                            len(ra[3] & rb[3]), disj, commute,
                                            bx[a], bx[b_], flock[a], flock[b_]))
                # feature: nest-A geometry of the pair
                ca, cb = bx[a], bx[b_]
                feat = ('samerow' if ca[1] == cb[1] else
                        'samecol' if ca[0] == cb[0] else 'generic')
                st['  [%s] commute=%s' % (feat, commute)] += 1
                st['  [vals %s] commute=%s' % ('eq' if flock[a] == flock[b_] else 'ne',
                                               commute)] += 1
            for t in ok:
                nb = send(P, t, 0, d)
                if nb is None: continue
                walk(nb[0], remaining - {t}, prefix + (t,))
        walk(M0, set(flock), ())
    return st, wit


if __name__ == '__main__':
    ms = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    mf = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    st, wit = run(ms, 4, mf)
    print('### SCOPE maxsize=%d maxflock=%d rows<=4  reproduce: python3 wakegeom.py %d %d'
          % (ms, mf, ms, mf))
    for k in sorted(st): print('  %-62s %d' % (k, st[k]))
    print()
    for key in wit:
        print('  witnesses[%s]: %d' % (key, len(wit[key])))
        for w in wit[key][:8]: print('     %s' % (w,))
