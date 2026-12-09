"""STEP 0, part 1: is the 12-06 grid's delta a FUNCTION of (alpha,beta,gamma)?

If not, NO deterministic local rule (classical, cylindric, or any other) can
reproduce G, and Step 0 is decided for the whole class at once.

Also tabulates, square by square, WHERE the classical backward rule fails, split by
the case of the rule -- in particular how many failures are the `r == 0` (top-row)
squares, which is exactly the index the cylindric rule treats differently (mod d).
"""
import sys, collections
sys.path.insert(0, '/home/clio/projects/proofs/code-1206-Q585-betaQ')
from core import *
from grid import grid, pad, rowdiff
from test2 import vword, beta_Q


def squares(sizes, n):
    """yield every interior unit square of every grid, as (alpha,beta,gamma,delta)."""
    for N0 in sizes:
        for a in range(1, N0):
            for lam in parts(a, n):
                for mu in parts(N0 - a, n):
                    for b, nu in hw_elements(lam, mu, n):
                        G, N, M = grid(b, lam, mu)
                        for i in range(1, N + 1):
                            for j in range(1, M + 1):
                                yield (lam, mu, nu, b, i, j,
                                       G[(i-1, j-1)], G[(i-1, j)],
                                       G[(i, j-1)], G[(i, j)])


if __name__ == '__main__':
    hi = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    fwd = collections.defaultdict(set)     # (al,be,ga) -> {de}
    bwd = collections.defaultdict(set)     # (be,ga,de) -> {al}
    st = collections.Counter()
    fail_examples = collections.defaultdict(list)
    for (lam, mu, nu, b, i, j, al, be, ga, de) in squares(range(2, hi + 1), 4):
        st['squares'] += 1
        fwd[(al, be, ga)].add(de)
        bwd[(be, ga, de)].add(al)
        # classify the square by the case of the classical rule
        if be != ga:
            st['case:be!=ga'] += 1
            pred = trim(tuple(min(x, y) for x, y in zip(pad(be, 9), pad(ga, 9))))
            ok = (pred == al)
            st['case:be!=ga:ok'] += ok
        else:
            r = rowdiff(be, de)            # 0-indexed row of the box delta/beta
            st['case:be==ga'] += 1
            st['case:be==ga:r=%d' % r] += 1
            if r == 0:
                pred = None                # classical has no row -1
            else:
                p = list(pad(be, 9)); p[r-1] -= 1; pred = trim(tuple(p))
            ok = (pred == al)
            st['case:be==ga:ok'] += ok
            st['case:be==ga:r=%d:ok' % r] += ok
        if not ok and len(fail_examples[(be == ga, be != ga and 0 or rowdiff(be, de) if be == ga else -1)]) < 3:
            fail_examples[(be == ga, rowdiff(be, de) if be == ga else -1)].append(
                (lam, mu, nu, i, j, al, be, ga, de))

    print('grids up to |nu| <= %d, n = 4' % hi)
    for k in sorted(st): print('  %-26s %d' % (k, st[k]))
    coll_f = {k: v for k, v in fwd.items() if len(v) > 1}
    coll_b = {k: v for k, v in bwd.items() if len(v) > 1}
    print('\ndistinct (al,be,ga) keys: %d   with >1 delta: %d' % (len(fwd), len(coll_f)))
    print('distinct (be,ga,de) keys: %d   with >1 alpha: %d' % (len(bwd), len(coll_b)))
    print('\nFORWARD collisions (al,be,ga) -> {delta}:')
    for k, v in sorted(coll_f.items())[:20]:
        print('   al=%s be=%s ga=%s  ->  %s' % (k[0], k[1], k[2], sorted(v)))
    print('\nBACKWARD collisions (be,ga,de) -> {alpha}:')
    for k, v in sorted(coll_b.items())[:20]:
        print('   be=%s ga=%s de=%s  ->  %s' % (k[0], k[1], k[2], sorted(v)))
    print('\nexample failing squares:')
    for k, exs in sorted(fail_examples.items()):
        print('  key be==ga?=%s r=%s' % k)
        for e in exs:
            print('     lam=%s mu=%s nu=%s at (i,j)=(%d,%d): al=%s be=%s ga=%s de=%s'
                  % (e[0], e[1], e[2], e[3], e[4], e[5], e[6], e[7], e[8]))
