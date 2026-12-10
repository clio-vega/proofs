"""ITEM 1, the DECISIVE form.  Striker Lemma 3.1's vacuous class is a property of a PAIR, not
of a state: t_p and t_q commute vacuously when at EVERY state at least one is a no-op.

So the question is not "how many (state, pair) combinations are dropped" but:

    is there a PAIR (a,b) of flock rhombi on some board such that NO reachable prefix state
    has both a and b simultaneously applicable?

Such a pair is exactly Striker's vacuous class.  It would commute vacuously under a
totalizing convention and it is INVISIBLE to the 324 biconditional, because the 324 is indexed
by (state, pair) with both applicable.  If such pairs exist, the 324/324 is silent about them
and the mechanism claim needs a scope line.  If they do not, Striker's mechanism is
structurally unavailable in this object and (L)'s mechanism stands as stated.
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
        # colive[(a,b)] = True if SOME reachable state has both applicable
        colive = defaultdict(bool)
        seen_together = defaultdict(bool)   # both still in nest A at some reachable state

        def walk(P, remaining, prefix):
            ok = set(t for t in remaining if applicable(P, t))
            for a, b_ in itertools.combinations(sorted(remaining), 2):
                seen_together[(a, b_)] = True
                if a in ok and b_ in ok: colive[(a, b_)] = True
            for t in ok:
                nb = send(P, t, 0, d)
                if nb is None: continue
                walk(nb[0], remaining - {t}, prefix + (t,))
        walk(M0, set(flock), ())
        for pr in seen_together:
            st['PAIRS (board, unordered pair) co-present in nest A at some state'] += 1
            if colive[pr]:
                st['  simultaneously live at SOME reachable state'] += 1
            else:
                st['  NEVER simultaneously live  == STRIKER VACUOUS CLASS'] += 1
                wit['striker-vacuous'].append((lam, mu, nu, bidx, pr))
    return st, wit


if __name__ == '__main__':
    ms = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    mf = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    st, wit = run(ms, 4, mf)
    print('### ITEM 1 DECISIVE: per-PAIR never-simultaneously-live census')
    print('### scope maxsize=%d maxflock=%d rows<=4  reproduce: python3 wakepartition3.py %d %d'
          % (ms, mf, ms, mf))
    for k in sorted(st): print('  %-70s %d' % (k, st[k]))
    print()
    print('  witnesses[striker-vacuous]: %d' % len(wit['striker-vacuous']))
    for w in wit['striker-vacuous'][:10]: print('     %s' % (w,))
