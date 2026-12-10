"""ITEM 1, REVIEW 2026-12-10.  Partition the legal adjacent-transposition pairs by MECHANISM.

WHY.  Q602c-wake-disjoint-iff-commute is held at `computed`, role `premise`, on a 324/324
biconditional "two adjacent legal A->B sends commute IFF their wakes are disjoint".  The
MEASUREMENT is not in doubt; the stated MECHANISM is, and the mechanism is what the premise
role exports.

Striker, "Rowmotion and generalized toggle groups", DMTCS 20:1 (2018) #17, Lemma 3.1, proof
verbatim (dmtcs.episciences.org/3962/pdf, p.10, read first-hand 2026-12-10):

    "If p < q but there exists r such that p < r < q, then for any I in J(P), if r in I,
     t_p(I) = I, and if r not in I, then t_q(I) = I.  So t_p and t_q commute."

i.e. a SECOND and distinct reason two local moves commute: they are never simultaneously
live.  A "commutes iff disjoint supports" biconditional misclassifies exactly those pairs.

THE TRANSLATION, and it is the whole content of this script.  Striker's toggles are TOTAL
maps on J(P) that act as the IDENTITY where inapplicable.  My sends are PARTIAL: send()
returns None where inapplicable.  These are two totalization conventions for the SAME event.
So Striker's vacuous class maps onto my ILLEGAL pairs -- which wakegeom.py filters out before
counting.  Hence two distinct things must be measured, and the old script measured neither:

  (A) OUTSIDE the census: how many candidate pairs are dropped for inapplicability?  That is
      the honest size of Striker's class under my convention.  If it is non-empty, the 324/324
      is a biconditional on a RESTRICTED domain and must say so.
  (B) INSIDE the census: the migration analogue of "no-op" is a send whose WAKE IS EMPTY --
      the journey displaces no tiles.  Such a send has disjoint wake from everything
      VACUOUSLY, so "disjoint wakes" would hold for a reason that is not about the pair at
      all.  This is the contamination hazard for class 1.

THREE CLASSES, as pre-registered in the brief:
  1. disjoint wakes AND both sends live (both wakes NON-EMPTY) -- what (L) claims to explain
  2. not simultaneously live (>=1 wake empty, or the pair dropped for inapplicability)
  3. the overlap (disjoint wakes AND not simultaneously live) -- what makes the "iff" ambiguous

Reproduce: python3 wakepartition.py 4 6
"""
import sys, copy, itertools
from collections import Counter, defaultdict
sys.path.insert(0, '/home/clio/projects/proofs/code-1207-Q602b')
sys.path.insert(0, '/home/clio/projects/proofs/code-1208-migration-order')
from boards import all_boards
from eng import *
from flock import box_of, induced, unit_dir, is_lr
from migrate import Board
from allorders import unique_flock, board_sig
from wakegeom import snap, journey_wake, send


def run(maxsize, rows=4, maxflock=6):
    st = Counter()
    wit = defaultdict(list)
    for bidx, (lam, mu, nu, M0) in enumerate(all_boards(maxsize, rows)):
        E, N = M0.nest[0]['u'], M0.nest[0]['w']
        d = unit_dir(N)
        flock = unique_flock(copy.deepcopy(M0), 0, E, N)
        if len(flock) > maxflock: continue
        bx = {t: box_of(M0, 0, M0.tiles[t][1], E, N) for t in flock}

        def walk(P, remaining, prefix):
            cells = {tt: ij for ij, tt in P.nest[0]['pos'].items()}
            # "ok" = removable from nest A without breaking the ideal.  Note: a rhombus NOT in
            # ok is exactly a move that is inapplicable at this state = Striker's no-op.
            ok = [t for t in remaining
                  if Board.is_ideal(set(P.nest[0]['pos']) - {cells[t]})]
            for a, b_ in itertools.combinations(sorted(remaining), 2):
                st['CANDIDATE unordered pairs at a reachable prefix'] += 1
                # --- (A) the domain restriction: why is a candidate dropped? ---
                if a not in ok or b_ not in ok:
                    st['  DROPPED: a move inapplicable at P (Striker no-op analogue)'] += 1
                    wit['noop-at-P'].append((lam, mu, nu, bidx, prefix, a, b_,
                                             a in ok, b_ in ok))
                    continue
                ra = send(P, a, 0, d); rb = send(P, b_, 0, d)
                if ra is None or rb is None:
                    st['  DROPPED: solo send stuck/illegal'] += 1
                    continue
                r2 = send(ra[0], b_, 0, d)
                r3 = send(rb[0], a, 0, d)
                if r2 is None or r3 is None:
                    st['  DROPPED: second send of one order illegal'] += 1
                    wit['second-send-illegal'].append((lam, mu, nu, bidx, prefix, a, b_,
                                                       r2 is None, r3 is None))
                    continue
                st['LEGAL PAIRS (both orders legal) == the 324 domain'] += 1
                Wa, Wb = ra[3], rb[3]
                disj = not (Wa & Wb)
                commute = (board_sig(r2[0]) == board_sig(r3[0]) and
                           ra[2] == r3[2] and rb[2] == r2[2])
                # --- (B) the three classes ---
                live = (len(Wa) > 0 and len(Wb) > 0)
                if disj and live:
                    cls = 'CLASS 1  disjoint wakes AND both live'
                elif not live:
                    cls = ('CLASS 3  OVERLAP: disjoint AND not simultaneously live'
                           if disj else 'CLASS 2  not simultaneously live, wakes INTERSECT')
                else:
                    cls = 'CLASS -  intersecting wakes, both live'
                st[cls] += 1
                st['    %s | commute=%s' % (cls[:9], commute)] += 1
                # pre-registered outcome 3: an intersecting-wake pair that NONETHELESS commutes
                if (not disj) and commute:
                    wit['OUTCOME-3 intersecting but commutes'].append(
                        (lam, mu, nu, bidx, prefix, a, b_, len(Wa & Wb)))
                if disj and not commute:
                    wit['disjoint but NOT commuting'].append(
                        (lam, mu, nu, bidx, prefix, a, b_))
                # wake-size distribution, to show the empty-wake class is or is not reachable
                st['      |W| sizes seen'] += 0
                wit['wakesizes'].append((len(Wa), len(Wb)))
                if len(Wa) == 0 or len(Wb) == 0:
                    wit['EMPTY WAKE'].append((lam, mu, nu, bidx, prefix, a, b_,
                                              len(Wa), len(Wb), disj, commute))
            for t in ok:
                nb = send(P, t, 0, d)
                if nb is None: continue
                walk(nb[0], remaining - {t}, prefix + (t,))
        walk(M0, set(flock), ())
    return st, wit


if __name__ == '__main__':
    ms = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    mf = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    st, wit = run(ms, 4, mf)
    print('### ITEM 1 MECHANISM PARTITION  maxsize=%d maxflock=%d rows<=4' % (ms, mf))
    print('### reproduce: python3 wakepartition.py %d %d' % (ms, mf))
    print()
    for k in sorted(st):
        if st[k] or 'sizes' in k: print('  %-66s %d' % (k, st[k]))
    print()
    sizes = Counter(wit['wakesizes'])
    allsz = Counter()
    for x, y in wit['wakesizes']: allsz[x] += 1; allsz[y] += 1
    print('  wake-size distribution over individual sends in legal pairs:')
    print('   ', dict(sorted(allsz.items())))
    print('  min wake size seen: %s' % (min(allsz) if allsz else 'n/a'))
    print()
    for key in ('EMPTY WAKE', 'OUTCOME-3 intersecting but commutes',
                'disjoint but NOT commuting', 'noop-at-P', 'second-send-illegal'):
        print('  witnesses[%s]: %d' % (key, len(wit[key])))
        for w in wit[key][:5]: print('     %s' % (w,))
