"""The switching sequence Sigma as a jdt-slide sequence, and udKP along it.

Sigma (as fixed in proofs/2026-11-13-Q585-H1-migration-is-switching.tex, and
proofs/code-1112c2-Q585/switch.py): for T an LR tableau on nu/mu, process the cells of
mu in DECREASING standard order of u_mu (bottom row first, right to left) and slide T
inward into each by ordinary jdt, ties -> the box below.  Record the intermediate
tableaux S^0 = T, S^1, ..., S^{|mu|} with the vacated outer cell DELETED (Iwao's
convention); the labels that Sigma writes into those cells are a separate readout.
"""
import sys
from collections import Counter
from udkp import *
from census import partitions, sub_partitions, skew_ssyt

def is_lr(T, nu, mu):
    """lattice word condition on the reverse reading word (rows top to bottom, right to left)"""
    word = []
    for r in range(1, len(nu)+1):
        for c in range(nu[r-1], part(mu, r), -1):
            word.append(T[(r, c)])
    cnt = Counter()
    for v in word:
        cnt[v] += 1
        if v > 1 and cnt[v] > cnt[v-1]: return False
    return True

def sigma_sequence(A):
    """A on nu/mu.  Returns the list [S^0,...,S^{|mu|}] of intermediate tableaux and the
    list of inside corners used (in order)."""
    seq = [A]; corners = []
    cur = A
    while cur.inner:
        mu = cur.inner
        k = len(mu)                 # bottom-most non-empty row of the current inner shape
        b = (k, mu[k-1])            # its rightmost cell  = decreasing u_mu standard order
        assert b in inside_corners(cur), (cur.outer, cur.inner, b)
        cur = slide(cur, b)
        corners.append(b); seq.append(cur)
    return seq, corners

def run(maxnu, n):
    st = Counter(); site = Counter(); site_disc = Counter()
    worst = None
    for sz in range(1, maxnu+1):
        for nu in partitions(sz):
            for mu in sub_partitions(nu):
                if not mu: continue
                for e in skew_ssyt(nu, mu, n):
                    A = Tab(nu, mu, e)
                    if not A.check(): continue
                    if not is_lr(e, nu, mu): continue      # LR tableaux only
                    st['lr_tabs'] += 1
                    seq, corners = sigma_sequence(A)
                    st['T'] += len(seq)-1
                    d = len(nu)+2; N = A.maxent()+2
                    for t in range(len(seq)-1):
                        P, Q_ = seq[t], seq[t+1]
                        for i in range(1, d+1):
                            for j in range(0, N+1):
                                l, r = udkp_at(P, Q_, i, j)
                                t1 = P.F(i+1,j+1)+Q_.F(i-1,j); t2 = P.F(i,j+1)+Q_.F(i,j)
                                site[(t,i,j)] += 1
                                st['checks'] += 1
                                st['ok' if l == r else 'bad'] += 1
                                if t1 != t2:
                                    site_disc[(t,i,j)] += 1; st['disc'] += 1
                                    st['disc_ok' if l == r else 'disc_bad'] += 1
                                if l == 0 and r == 0: st['zerozero'] += 1
    return st, site, site_disc

if __name__ == '__main__':
    maxnu, n = int(sys.argv[1]), int(sys.argv[2])
    st, site, site_disc = run(maxnu, n)
    print('=== Sigma-sequence census, |nu| <= %d, entries 1..%d, LR tableaux only ===' % (maxnu, n))
    for k in sorted(st): print('  %-10s %d' % (k, st[k]))
    print('  distinct (t,i,j) sites: %d ; discriminating sites: %d'
          % (len(site), len(site_disc)))
    print()
    print('  per-t breakdown:  t : sites tested / discriminating / failed(always 0 if above says so)')
    ts = sorted({t for (t,i,j) in site})
    for t in ts:
        tot = sum(v for (tt,i,j), v in site.items() if tt == t)
        dsc = sum(v for (tt,i,j), v in site_disc.items() if tt == t)
        print('    t=%-3d  %8d / %8d' % (t, tot, dsc))
