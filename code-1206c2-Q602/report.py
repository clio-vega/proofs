"""Per-(t,i,j) reporting, non-vacuity accounting, and lesions with named witnesses."""
import sys
from collections import Counter
from udkp import *
from census import partitions, sub_partitions, skew_ssyt, corner_rows

LESIONS = ['min', 'shift', 'swapbr', 'noempty']

def noempty_F(T, i, j):
    """F computed WITHOUT the empty-box-as-0 convention (filled boxes only)."""
    if i <= 0: return 0
    return sum(1 for (r, c), v in T.e.items() if r <= i and v <= j)

def udkp_noempty(A, B, i, j):
    lhs = noempty_F(A, i, j) + noempty_F(B, i, j+1)
    t1 = noempty_F(A, i+1, j+1) + noempty_F(B, i-1, j)
    t2 = noempty_F(A, i, j+1)   + noempty_F(B, i, j)
    return lhs, max(t1, t2)

def allslides(maxnu, n):
    for sz in range(1, maxnu+1):
        for nu in partitions(sz):
            for mu in sub_partitions(nu):
                if not mu: continue
                for e in skew_ssyt(nu, mu, n):
                    A = Tab(nu, mu, e)
                    if not A.check(): continue
                    for b in inside_corners(A):
                        B, path = slide(A, b, trace=True)
                        yield A, B, b, path

def main(maxnu, n):
    site = Counter(); site_disc = Counter(); site_fail = Counter()
    tot = Counter()
    les_ok = Counter(); les_bad = Counter(); witness = {}
    nslide = 0
    for A, B, b, path in allslides(maxnu, n):
        nslide += 1
        d = len(A.outer) + 2; N = A.maxent() + 2
        for i in range(1, d+1):
            for j in range(0, N+1):
                l, r = udkp_at(A, B, i, j)
                t1 = A.F(i+1, j+1) + B.F(i-1, j); t2 = A.F(i, j+1) + B.F(i, j)
                site[(i, j)] += 1
                tot['checks'] += 1
                if l == r: tot['ok'] += 1
                else: tot['bad'] += 1; site_fail[(i, j)] += 1
                if t1 != t2:                     # the max is DISCRIMINATING here
                    site_disc[(i, j)] += 1; tot['disc'] += 1
                    if l == r: tot['disc_ok'] += 1
                if l == 0 and r == 0: tot['zerozero'] += 1
                for v in LESIONS:
                    ll, rr = (udkp_noempty(A, B, i, j) if v == 'noempty'
                              else udkp_at(A, B, i, j, variant=v))
                    if ll == rr: les_ok[v] += 1
                    else:
                        les_bad[v] += 1
                        if v not in witness:
                            witness[v] = (A.outer, A.inner, dict(A.e), b, i, j, ll, rr)
    print('=== CENSUS  |nu| <= %d, entries 1..%d ===' % (maxnu, n))
    print('slides: %d   udKP checks: %d   pass: %d   fail: %d'
          % (nslide, tot['checks'], tot['ok'], tot['bad']))
    print('of which the two max-branches DIFFER (max is load-bearing): %d  (pass %d)'
          % (tot['disc'], tot['disc_ok']))
    print('of which both sides are 0 = 0 (degenerate):                 %d' % tot['zerozero'])
    print()
    print('per-(i,j) site table:  i \\ j   tested / discriminating / failed')
    js = sorted({j for (i, j) in site}); iss = sorted({i for (i, j) in site})
    print('      ' + ''.join('%14s' % ('j=%d' % j) for j in js))
    for i in iss:
        print('i=%-3d ' % i + ''.join('%14s' % ('%d/%d/%d' % (site[(i, j)], site_disc[(i, j)],
                                                              site_fail[(i, j)])) for j in js))
    print()
    print('=== LESIONS ===')
    print('NOTE: the brief\'s lesion 1 "swap the two max arguments" is VOID: max(a,b)==max(b,a)')
    print('      identically.  Replaced by "swapbr" = swap WHICH tableau each branch reads.')
    for v in LESIONS:
        n_ok, n_bad = les_ok[v], les_bad[v]
        print('  %-9s pass %6d / fail %6d   (%.1f%% fail)' % (v, n_ok, n_bad,
              100.0*n_bad/max(1, n_ok+n_bad)))
        if v in witness:
            o, inn, e, bb, i, j, ll, rr = witness[v]
            print('     first witness: nu=%s mu=%s entries=%s corner=%s at (i,j)=(%d,%d): lhs %d vs rhs %d'
                  % (o, inn, dict(sorted(e.items())), bb, i, j, ll, rr))
        else:
            print('     *** NO WITNESS: this lesion is VOID on the census ***')

if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]))
