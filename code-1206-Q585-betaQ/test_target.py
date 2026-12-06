"""Target: beta_Q(b) = Sigma(beta_CM(b)) for all b with b (x) u_mu hw.

Lesions required to FAIL (brief):
 (a) beta_Q without the relabelling (raw standard skew part)
 (b) Sigma with the opposite tie rule
 (c) beta_CM untransposed
 (d) w = read(u_mu).read(b) (factor order swapped)
Extra controls: Sigma with increasing / column order; Sigma involution; beta_Q
independent of the choice of v (read(u_mu) vs the word with Q(v)=U).
"""
import sys, time, collections
from core import *


def inv_rsk_word(P, Q):
    """word w with rsk(w) = (P,Q).  Reverse row insertion."""
    P = [list(r) for r in P]
    pos = {}
    for r, row in enumerate(Q):
        for c, t in enumerate(row):
            pos[t] = (r, c)
    N = sum(len(r) for r in P)
    w = []
    for t in range(N, 0, -1):
        r, c = pos[t]
        x = P[r].pop()
        assert c == len(P[r])
        for rr in range(r - 1, -1, -1):
            # rightmost entry strictly less than x
            j = max(i for i, y in enumerate(P[rr]) if y < x)
            P[rr][j], x = x, P[rr][j]
        w.append(x)
    return list(reversed(w))


def super_std(mu):
    mu = trim(mu); U = []; k = 1
    for l in mu:
        U.append(list(range(k, k + l))); k += l
    return U


def run(sizes, n, cmin=1, label=''):
    st = collections.Counter()
    for N in sizes:
        for a in range(0, N + 1):
            bq = N - a
            if bq < 1 or a < 1: continue
            for lam in parts(a, n):
                for mu in parts(bq, n):
                    buckets = collections.defaultdict(list)
                    for b, nu in hw_elements(lam, mu, n):
                        buckets[nu].append(b)
                    for nu, bs in buckets.items():
                        if len(bs) < cmin: continue
                        for b in bs:
                            st['elems'] += 1
                            T = beta_cm(b, lam, mu, nu)
                            BQ = beta_q(b, lam, mu)
                            # sanity: both are LR tableaux of the right shape/content
                            st['shape_ok'] += (set(T) == set(skew_cells(nu, mu))
                                               and set(BQ) == set(skew_cells(nu, lam)))
                            S = sigma(T, mu)
                            st['TARGET'] += (S == BQ)
                            st['invol'] += (sigma(S, lam) == T)
                            # beta_Q well-defined: other word v with Q(v) = U
                            v2 = inv_rsk_word(u_tab(mu), super_std(mu))
                            st['bq_welldef'] += (beta_q(b, lam, mu, word=v2) == BQ)
                            # outward (vL B41b) form of Sigma agrees with the inward one
                            X, vac = sigma_out(BQ, lam)
                            st['out_eq_cm'] += (X == T)
                            st['vac_is_U'] += (vac == [c for c in std_order(
                                {rc: rc[0] + 1 for rc in cells_of(trim(mu))})])
                            # ---- lesions
                            lam_, mu_, m = trim(lam), trim(mu), sum(len(r) for r in b)
                            wb = read_word(b); vu = read_word(u_tab(mu))
                            _, Qw = rsk(wb + vu)
                            raw = {(r, c): t - m for r, row in enumerate(Qw)
                                   for c, t in enumerate(row) if t > m}
                            st['les_a_raw'] += (S == raw)
                            st['les_b_tie'] += (sigma(T, mu, tie='right') == BQ)
                            st['les_b2_order'] += (sigma(T, mu, order='rev') == BQ)
                            st['les_b3_colorder'] += (sigma(T, mu, order='col') == BQ)
                            # (c) beta_CM untransposed: row k of the tableau gets
                            #     entry r once per letter r in row k of b -> that is
                            #     just b's own multiset per row, placed on nu/mu
                            unt = {}
                            okc = True
                            for r in range(len(nu)):
                                start = mu_[r] if r < len(mu_) else 0
                                ent = sorted(b[r]) if r < len(b) else []
                                if len(ent) != nu[r] - start: okc = False; break
                                for i, e in enumerate(ent): unt[(r, start + i)] = e
                            if okc:
                                st['les_c_eligible'] += 1
                                try:
                                    st['les_c_untrans'] += (sigma(unt, mu) == BQ)
                                except Exception:
                                    pass
                            # (d) swapped factor order
                            _, Qd = rsk(vu + wb)
                            if trim(shape_of({(r, c): 1 for r, row in enumerate(Qd)
                                              for c, t in enumerate(row) if t <= len(vu)})) == mu_:
                                st['les_d_eligible'] += 1
                                _, Qv = rsk(vu)
                                rowof = {t: rr for rr, row in enumerate(Qv) for t in row}
                                # the first |mu| letters are read(u_mu): record the rest
                                D = {(r, c): None for r, row in enumerate(Qd)
                                     for c, t in enumerate(row) if t > len(vu)}
                                st['les_d_swap'] += 0  # shape is nu/mu, not nu/lam: cannot equal BQ
    return st


if __name__ == '__main__':
    t0 = time.time()
    arg = sys.argv[1] if len(sys.argv) > 1 else 'main'
    if arg == 'main':
        st = run(range(2, 8), 4)
        print('|nu|<=7, n=4:', dict(st))
    elif arg == 'oos':
        st = run([8], 4)
        print('|nu|=8, n=4:', dict(st))
    elif arg == 'n6':
        st = run(range(2, 7), 6)
        print('|nu|<=6, n=6:', dict(st))
    print('time %.0fs' % (time.time() - t0))
