"""The two-send local analysis (sec:gap's own prescription), for the PURE A->B pair.

Q597-MC-BC ("a B-send and a C-send commute") and G1-SW-column-swap ("for an adjacent pair,
exchanging the two DESTINATIONS gives the same board") are both indexed by destination and
both mixed B/C.  A whole-flock A->B migration is pure B/B, so neither applies.  This script
measures the pure B/B diamond from scratch.

For every legal order sigma and every position k such that sigma.s_k is also legal, write
P for the board after the first k-1 sends and a,b for the two rhombi sent at k,k+1.  Measure

  (D1) board(a then b) == board(b then a)                 -- the diamond on the BOARD
  (D2) {landing cells} equal as SETS
  (D3) pointwise equal, or SWAPPED

and cross-tabulate (D3) against the FLOCK / SOP status of the two full orders.  Because
(D1)+(D2) make the two runs agree from step k+2 on, and a packed rhombus never moves again:

        readout(sigma) == readout(sigma.s_k)
            <==>  the pair does not swap, or f(a) == f(b).

So the local lemma (L) needed for Conjecture D is exactly

   (L)  sigma and sigma.s_k both FLOCK+SOP  ==>  the pair does not swap, or f(a)==f(b).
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


def trace(M0, order, flock, bx, E, N):
    """A->B migration recording the landing cell of each sent tile, in the induced frame."""
    b = copy.deepcopy(M0); d = unit_dir(N)
    inv = {t: ij for ij, t in b.nest[0]['pos'].items()}
    arr = []; dst = None
    for t in order:
        cell = inv[t]
        if not Board.is_ideal(set(b.nest[0]['pos']) - {cell}): return None
        del b.nest[0]['pos'][cell]
        try: R, X, ij, st = b.journey(t, 0, d)
        except RuntimeError: return None
        if dst is not None and dst != X: return None
        dst = X; arr.append((t, R))
    E2, N2, ang = induced(b, dst, E, N)
    land = {t: box_of(b, dst, b.tiles[R][1], E2, N2) for t, R in arr}
    boxes = {land[t]: flock[t] for t, R in arr}
    match = {bx[t]: land[t] for t, R in arr}
    return dict(sig=board_sig(b), land=land, boxes=boxes, match=match, lr=is_lr(boxes))


def run(maxsize, rows=4, maxflock=6):
    st = Counter(); wit = defaultdict(list)
    for bidx, (lam, mu, nu, M0) in enumerate(all_boards(maxsize, rows)):
        E, N = M0.nest[0]['u'], M0.nest[0]['w']
        flock = unique_flock(copy.deepcopy(M0), 0, E, N)
        if len(flock) > maxflock: continue
        bx = {t: box_of(M0, 0, M0.tiles[t][1], E, N) for t in flock}
        gA = {bx[t]: flock[t] for t in flock}
        R = {}
        for perm in itertools.permutations(sorted(flock)):
            r = trace(M0, perm, flock, bx, E, N)
            if r is not None:
                r['sop'] = std_pres(r['match'], gA, 0)
                r['ro'] = tuple(sorted(r['boxes'].items()))
                R[perm] = r
        for perm, r in R.items():
            for k in range(len(perm) - 1):
                q = list(perm); q[k], q[k+1] = q[k+1], q[k]; q = tuple(q)
                if q not in R or q < perm: continue      # each unordered edge once
                r2 = R[q]; a, b_ = perm[k], perm[k+1]
                st['legal adjacent-transposition pairs'] += 1
                d1 = (r['sig'] == r2['sig'])
                set_eq = ({r['land'][a], r['land'][b_]} == {r2['land'][a], r2['land'][b_]})
                pointwise = (r['land'][a] == r2['land'][a] and r['land'][b_] == r2['land'][b_])
                swapped = set_eq and not pointwise
                st['(D1) board diamond holds'] += d1
                st['(D1) board diamond FAILS'] += (not d1)
                st['(D2) landing-cell SETS equal'] += set_eq
                st['(D2) landing-cell sets DIFFER'] += (not set_eq)
                st['(D3) pointwise equal'] += pointwise
                st['(D3) SWAPPED'] += swapped
                st['  tail of the order is identical from k+2 on (D1&D2)'] += (d1 and set_eq)
                eqval = (flock[a] == flock[b_])
                st['  swapped with EQUAL f-values (readout still equal)'] += (swapped and eqval)
                st['  swapped with DIFFERENT f-values (readout differs)'] += (
                    swapped and not eqval)
                # the predicted equivalence
                ro_eq = (r['ro'] == r2['ro'])
                pred = pointwise or (swapped and eqval)
                st['  PREDICTION readout-equal <=> (no swap or equal values): agrees'] += (
                    ro_eq == pred)
                if ro_eq != pred:
                    wit['prediction'].append((lam, mu, nu, bidx, perm, q))
                # cross-tabulation against FLOCK / SOP
                cls = ('F' if r['lr'] else '-') + ('S' if r['sop'] else '-') + '/' + \
                      ('F' if r2['lr'] else '-') + ('S' if r2['sop'] else '-')
                st['  [%s] swapped=%s' % (cls, swapped)] += 1
                if r['lr'] and r['sop'] and r2['lr'] and r2['sop']:
                    st['(L) both FLOCK+SOP: pairs'] += 1
                    st['(L) both FLOCK+SOP: SWAPPED  <-- (L) fails if >0 with diff values'] += swapped
                    st['(L) both FLOCK+SOP: readout equal'] += ro_eq
                    if not ro_eq: wit['Lfail'].append((lam, mu, nu, bidx, perm, q))
                if swapped and not eqval:
                    wit['swapdiff'].append((lam, mu, nu, bidx, perm, q, cls,
                                            flock[a], flock[b_]))
    return st, wit


if __name__ == '__main__':
    ms = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    mf = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    st, wit = run(ms, 4, mf)
    print('### SCOPE maxsize=%d maxflock=%d rows<=4  reproduce: python3 localdiamond.py %d %d'
          % (ms, mf, ms, mf))
    for k in sorted(st): print('  %-66s %d' % (k, st[k]))
    print()
    for key in wit:
        print('  witnesses[%s]: %d' % (key, len(wit[key])))
        for w in wit[key][:6]: print('     %s' % (w,))
