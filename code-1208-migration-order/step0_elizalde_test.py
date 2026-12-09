"""STEP 0, part 2: score the 12-06 grid against Elizalde's cylindric rule,
with the mandatory vacuity gate run FIRST.

Modelling decision, stated before scoring (brief, second append, item 3):
the grid carries ORDINARY partitions with at most n = 4 rows.  To put them in
Lambda_{d,L} I pad to length d and use the periodicity rho_{i+d} = rho_i - L.
Honest minimal choice: d = 4 (= the row bound n).  L must satisfy the horizontal-strip
condition at the wrap, lam_1 <= mu_d + L, so L >= max part; I use L = 99 (any L large
enough works, and the i=1 term is L-INDEPENDENT because the +L cancels:
min{ul_d+L, lr_d+L} - (ll_d+L) = min{ul_d, lr_d} - ll_d).  d = 5, 6, 8 also run,
to show the verdict does not depend on the choice.

THE GATE: the cylindric rule differs from the classical one in exactly one place,
the i = 1 term
        W  :=  min{ul_d, lr_d} - ll_d        (cylindric)   vs   0   (classical).
If W = 0 on every square, the two rules are literally the same function on this data
and any "pass" is vacuous.
"""
import sys, collections
sys.path.insert(0, '/home/clio/projects/proofs/code-1206-Q585-betaQ')
sys.path.insert(0, '/home/clio/projects/scratch/prove-20261208c1')
from core import parts, trim, hw_elements
from grid import grid
from elizalde import forward, backward, classical_forward


def padd(lam, d):
    lam = tuple(trim(lam))
    assert len(lam) <= d, (lam, d)
    return list(lam) + [0] * (d - len(lam))


def run(hi, d, L):
    st = collections.Counter()
    per_grid = collections.Counter()
    witness = []
    for N0 in range(2, hi + 1):
        for a in range(1, N0):
            for lam in parts(a, 4):
                for mu in parts(N0 - a, 4):
                    for b, nu in hw_elements(lam, mu, 4):
                        st['elems'] += 1
                        G, N, M = grid(b, lam, mu)
                        gf = gb = gw = 0      # per-grid failure counters
                        for i in range(1, N + 1):
                            for j in range(1, M + 1):
                                ll = padd(G[(i-1, j-1)], d)
                                ul = padd(G[(i,   j-1)], d)
                                lr = padd(G[(i-1, j  )], d)
                                ur = padd(G[(i,   j  )], d)
                                st['squares'] += 1
                                # --- the gate: does the wrap term bite?
                                W = min(ul[d-1], lr[d-1]) - ll[d-1]
                                st['wrap_nonzero'] += (W != 0)
                                gw += (W != 0)
                                # --- forward: cylindric vs classical vs truth
                                fc = forward(ll, ul, lr, d, L)
                                fk = classical_forward(ll, ul, lr, d)
                                st['fwd_cyl_ok'] += (fc == ur)
                                st['fwd_cls_ok'] += (fk == ur)
                                st['fwd_rules_differ'] += (fc != fk)
                                gf += (fc != ur)
                                # --- backward: cylindric predicts ll from (ul,lr,ur)
                                bc = backward(ur, ul, lr, d, L)
                                st['bwd_cyl_ok'] += (bc == ll)
                                gb += (bc != ll)
                                if fc != ur and len(witness) < 6 and W != 0:
                                    witness.append(('wrap-live fwd fail', lam, mu, nu, i, j,
                                                    ll, ul, lr, ur, fc, fk, W))
                        per_grid['fwd_cyl_allok'] += (gf == 0)
                        per_grid['bwd_cyl_allok'] += (gb == 0)
                        per_grid['wrap_live'] += (gw > 0)
    return st, per_grid, witness


if __name__ == '__main__':
    hi = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    for d, L in [(4, 99), (5, 99), (6, 99), (8, 99), (4, 7)]:
        st, pg, wit = run(hi, d, L)
        print('=== d = %d, L = %d  (|nu| <= %d, n = 4) ===' % (d, L, hi))
        print('   grids %d   squares %d' % (st['elems'], st['squares']))
        print('   GATE  squares where the wrap term W != 0 : %d / %d'
              % (st['wrap_nonzero'], st['squares']))
        print('   GATE  squares where cylindric != classical as a FUNCTION: %d / %d'
              % (st['fwd_rules_differ'], st['squares']))
        print('   GATE  grids with at least one live wrap square : %d / %d'
              % (pg['wrap_live'], st['elems']))
        print('   forward  cylindric correct %d / %d squares;  classical %d / %d'
              % (st['fwd_cyl_ok'], st['squares'], st['fwd_cls_ok'], st['squares']))
        print('   backward cylindric correct %d / %d squares' % (st['bwd_cyl_ok'], st['squares']))
        print('   per grid: cylindric forward all-ok %d / %d ; backward all-ok %d / %d'
              % (pg['fwd_cyl_allok'], st['elems'], pg['bwd_cyl_allok'], st['elems']))
        if wit:
            print('   witnesses with a LIVE wrap and a forward failure:')
            for w in wit:
                print('     %s lam=%s mu=%s nu=%s (i,j)=(%d,%d) W=%d' % (w[0], w[1], w[2], w[3], w[4], w[5], w[12]))
                print('        ll=%s ul=%s lr=%s  ur(true)=%s  cyl=%s  cls=%s' % (w[6], w[7], w[8], w[9], w[10], w[11]))
        print()
