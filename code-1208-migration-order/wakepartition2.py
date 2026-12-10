"""ITEM 1 follow-up: is Striker's vacuity STRUCTURALLY unavailable, or merely out of sample?

Striker Lemma 3.1's vacuous class needs a move that is a no-op at EVERY state.  My 324 domain
excludes non-simultaneously-live pairs BY DEFINITION, so "class 2 is empty" there is a
tautology, not evidence.  The informative question is about the 2884 DROPPED pairs: when a is
inapplicable at P, is it inapplicable FOREVER (Striker's situation) or only until b moves
(a temporary ideal-condition block, which is NOT Striker's mechanism)?

For each dropped pair (a,b) with a inapplicable and b applicable at P, send b and re-test a.
Also report, per pair, whether a is applicable at SOME reachable state at all.
"""
import sys, copy, itertools
from collections import Counter, defaultdict
sys.path.insert(0, '/home/clio/projects/proofs/code-1207-Q602b')
sys.path.insert(0, '/home/clio/projects/proofs/code-1208-migration-order')
from boards import all_boards
from flock import box_of, unit_dir
from migrate import Board
from allorders import unique_flock
from wakegeom import send


def applicable(P, t):
    cells = {tt: ij for ij, tt in P.nest[0]['pos'].items()}
    if t not in cells: return False
    return Board.is_ideal(set(P.nest[0]['pos']) - {cells[t]})


def run(maxsize, rows=4, maxflock=6):
    st = Counter(); wit = defaultdict(list)
    for bidx, (lam, mu, nu, M0) in enumerate(all_boards(maxsize, rows)):
        E, N = M0.nest[0]['u'], M0.nest[0]['w']
        d = unit_dir(N)
        flock = unique_flock(copy.deepcopy(M0), 0, E, N)
        if len(flock) > maxflock: continue

        def walk(P, remaining, prefix):
            ok = [t for t in remaining if applicable(P, t)]
            for a, b_ in itertools.combinations(sorted(remaining), 2):
                ia, ib = a in ok, b_ in ok
                if ia and ib: continue            # in the 324 domain, handled elsewhere
                st['DROPPED pairs (not simultaneously live at P)'] += 1
                if not ia and not ib:
                    st['  NEITHER applicable at P'] += 1
                    continue
                dead, live = (a, b_) if not ia else (b_, a)
                nb = send(P, live, 0, d)
                if nb is None:
                    st['  live send failed (skip)'] += 1; continue
                if applicable(nb[0], dead):
                    st['  TEMPORARY block: dead move becomes applicable after the live one'] += 1
                else:
                    st['  STILL blocked after the live move (Striker-shaped candidate)'] += 1
                    wit['still-blocked'].append((lam, mu, nu, bidx, prefix, dead, live))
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
    print('### ITEM 1 FOLLOW-UP: temporary vs permanent block.  maxsize=%d maxflock=%d' % (ms, mf))
    print('### reproduce: python3 wakepartition2.py %d %d' % (ms, mf))
    for k in sorted(st): print('  %-70s %d' % (k, st[k]))
    print()
    print('  witnesses[still-blocked]: %d' % len(wit['still-blocked']))
    for w in wit['still-blocked'][:6]: print('     %s' % (w,))
