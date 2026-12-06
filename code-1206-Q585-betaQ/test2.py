"""Corrected harness.  beta_Q uses the word v with P(v)=u_mu, Q(v)=std(u_mu)=U.
Census is reported per cell (lam,mu,nu) with the multiplicity c = c^nu_{lam mu},
because at c=1 both sides are forced (both maps are bijections onto a singleton):
the target has content only at c >= 2.
"""
import sys, time, collections
from core import *


def inv_rsk_word(P, Q):
    P = [list(r) for r in P]
    pos = {}
    for r, row in enumerate(Q):
        for c, t in enumerate(row):
            pos[t] = (r, c)
    N = sum(len(r) for r in P); w = []
    for t in range(N, 0, -1):
        r, c = pos[t]; x = P[r].pop(); assert c == len(P[r])
        for rr in range(r - 1, -1, -1):
            j = max(i for i, y in enumerate(P[rr]) if y < x)
            P[rr][j], x = x, P[rr][j]
        w.append(x)
    return list(reversed(w))


def super_std(mu):
    mu = trim(mu); U = []; k = 1
    for l in mu:
        U.append(list(range(k, k + l))); k += l
    return U


def vword(mu):
    return inv_rsk_word(u_tab(mu), super_std(mu))


def beta_Q(b, lam, mu):
    return beta_q(b, lam, mu, word=vword(mu))


def Uorder(mu):
    """cells of mu in std(u_mu) order = reading order (row 0 L->R, row 1, ...)"""
    return cells_of(trim(mu))


def run(sizes, n, cmin=1):
    st = collections.Counter()
    for N in sizes:
        for a in range(1, N):
            for lam in parts(a, n):
                for mu in parts(N - a, n):
                    buckets = collections.defaultdict(list)
                    for b, nu in hw_elements(lam, mu, n):
                        buckets[nu].append(b)
                    v = vword(mu)
                    for nu, bs in buckets.items():
                        c = len(bs)
                        if c < cmin: continue
                        st['cells'] += 1; st['cells_c>=2'] += (c >= 2)
                        for b in bs:
                            st['elems'] += 1; st['elems_c>=2'] += (c >= 2)
                            T = beta_cm(b, lam, mu, nu)
                            BQ = beta_Q(b, lam, mu)
                            st['shape_ok'] += (set(T) == set(skew_cells(nu, mu))
                                               and set(BQ) == set(skew_cells(nu, lam)))
                            S = sigma(T, mu)
                            hit = (S == BQ)
                            st['TARGET'] += hit
                            if c >= 2: st['TARGET_c>=2'] += hit
                            st['invol'] += (sigma(S, lam) == T)
                            # (II) outward form of Sigma  (vL SLC B41b Prop 3.2.1)
                            X, vac = sigma_out(BQ, lam)
                            st['out_eq_cm'] += (X == T)
                            st['vac_in_Uorder'] += (vac == Uorder(mu))
                            # std(beta_Q) order == insertion order of v into b
                            ins = insertion_cells(read_word(b) + v)[len(read_word(b)):]
                            st['std_is_insertion_order'] += (std_order(BQ) == ins)
                            # ---------------- lesions
                            m = len(read_word(b))
                            _, Qw = rsk(read_word(b) + v)
                            raw = {(r, cc): t - m for r, row in enumerate(Qw)
                                   for cc, t in enumerate(row) if t > m}
                            st['LES a raw (no relabel)'] += (S == raw)
                            st['LES b tie=right'] += (sigma(T, mu, tie='right') == BQ)
                            st['LES b2 increasing order'] += (sigma(T, mu, order='rev') == BQ)
                            st['LES b3 column order'] += (sigma(T, mu, order='col') == BQ)
                            st['LES c v=read(u_mu)'] += (beta_q(b, lam, mu) == S)
                            # (d) factor order swapped: record b's letters in v.read(b)
                            _, Qd = rsk(v + read_word(b))
                            M = len(v)
                            stdb = standardise({(r, cc): x for r, row in enumerate(b)
                                                for cc, x in enumerate(row)})
                            bval = {stdb[k]: ({(r, cc): x for r, row in enumerate(b)
                                               for cc, x in enumerate(row)})[k] for k in stdb}
                            D = {(r, cc): bval[t - M] for r, row in enumerate(Qd)
                                 for cc, t in enumerate(row) if t > M}
                            st['LES d swapped == bCM'] += (D == T)
                            # (e) outward form with ties right-to-left (vL tie-rule lesion)
                            Xe, vace = sigma_out_tie(BQ, lam)
                            st['LES e out ties R->L'] += (Xe == T)
    return st


def sigma_out_tie(L, lam):
    lam = trim(lam)
    X = {(r, c): r + 1 for r, l in enumerate(lam) for c in range(l)}
    order = sorted(L, key=lambda rc: (L[rc], -rc[1], rc[0]))
    vac = []
    for cell in order:
        X, d = slide_out(X, cell, None); vac.append(d)
    return X, vac


if __name__ == '__main__':
    t0 = time.time()
    a = sys.argv[1] if len(sys.argv) > 1 else 'main'
    if a == 'main':   st = run(range(2, 8), 4);     tag = '|nu|<=7, n=4'
    elif a == 'oos':  st = run([8], 4);             tag = '|nu|=8, n=4'
    elif a == 'oos9': st = run([9], 4, cmin=2);     tag = '|nu|=9, n=4, c>=2'
    elif a == 'n6':   st = run(range(2, 7), 6);     tag = '|nu|<=6, n=6'
    elif a == 'n5big':st = run([8, 9], 5, cmin=2);  tag = '|nu|=8,9, n=5, c>=2'
    print(tag)
    for k, v in st.items(): print('  %-32s %d' % (k, v))
    print('time %.0fs' % (time.time() - t0))
