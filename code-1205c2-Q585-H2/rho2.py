"""Test the route  Sigma = rho1 =[DK Thm 4]= rho2 = tau^{-1} xi gamma  (PV l.1529-1690)  vs  beta_CM C beta_CM^{-1}.
Lemma theta (mine): C(b (x) u_mu) = xi(t) (x) u_lam  where xi(b (x) u_mu) = c_lam (x) t   [c_lam = lw of B(lam)].
PV notation (lam,mu,nu)_PV = (nu,mu,lam)_ours.  A in LR(nu/mu; lam) (ours) = beta_CM(b)."""
import sys
from collections import Counter
from fresh import *

def recmat(T, L, m):  # c[i][j] = # of j's in row i   (1-based i,j; padded)
    c = [[0]*(m+1) for _ in range(L+2)]
    for (r, cc), v in T.items(): c[r+1][v] += 1
    return c

def tab_from_rec(D, shape):
    T = {}
    for i in range(1, len(shape)+1):
        col = 0
        for j in range(1, len(D[i])):
            for _ in range(D[i][j]): T[(i-1, col)] = j; col += 1
        assert col == shape[i-1], (D, shape)
    return T

def gamma_pv(A, nu, mu, l):
    """PV: A in LR(lam_PV/mu_PV, nu_PV) = LR(nu/mu; lam) ours, l = ell(lam_PV) (or padded).
    d_{ij} = sum_{q=0}^{l-j} c_{l-j+i,q} - sum_{q=0}^{l-j+1} c_{l-j+1+i,q};  c_{i0}=mu_i."""
    m = l
    c = [[0]*(m+2) for _ in range(2*l+3)]
    rc = recmat(A, l, m)
    for i in range(1, l+1):
        c[i][0] = mu[i-1] if i-1 < len(mu) else 0
        for j in range(1, m+1): c[i][j] = rc[i][j] if i < len(rc) else 0
    D = [[0]*(l+1) for _ in range(len(mu)+1)]
    for i in range(1, len(mu)+1):
        for j in range(1, l+1):
            s1 = sum(c[l-j+i][q] for q in range(0, l-j+1)) if l-j+i <= l else 0
            s2 = sum(c[l-j+1+i][q] for q in range(0, l-j+2)) if l-j+1+i <= l else 0
            D[i][j] = s1 - s2
    return tab_from_rec(D, mu)

def run(sizes, n, only2=True):
    st = Counter()
    for N in sizes:
        for nu in partitions(N, n):
            for k in range(1, N):
                for mu in partitions(k, n):
                    if len(mu) > len(nu) or any(mu[i] > nu[i] for i in range(len(mu))): continue
                    for lam in partitions(N-k, n):
                        Ts = [T for T in ssyt_skew(nu, mu, n, lam) if is_LR(T)]
                        if not Ts or (only2 and len(Ts) < 2): continue
                        for A in Ts:
                            st['elems'] += 1
                            b = beta_cm_inv(A, lam)
                            cp, tail = hk(b, can(mu), lam, mu, n)
                            # Lemma theta
                            x = xi_word(read(b) + read(can(mu)), n)
                            cl = xi_tab(can(lam), lam, (), n)
                            first, t = P_of(x[:sum(lam)]), P_of(x[sum(lam):])
                            st['lw first factor = c_lam'] += first == cl
                            st['Lemma theta: C = xi(t) (x) u_lam'] += (xi_tab(t, mu, (), n) == cp and tail == can(lam))
                            # PV gamma, l = ell(nu) and l = n
                            for tag, l in (('l=ell(nu)', len(nu)), ('l=n', n)):
                                try:
                                    g = gamma_pv(A, nu, mu, l)
                                except AssertionError:
                                    st['gamma fails ' + tag] += 1; continue
                                st['gamma == t  ' + tag] += g == t
                                rho2 = beta_cm(xi_tab(g, mu, (), l), mu, lam, nu) if True else None
                                _, S = sigma_jdt(A, mu)
                                st['rho2 == Sigma  ' + tag] += rho2 == S
                                st['rho2 == bCM C bCM^-1  ' + tag] += rho2 == beta_cm(cp, mu, lam, nu)
    return st

if __name__ == '__main__':
    sizes = [int(x) for x in sys.argv[1].split(',')]; n = int(sys.argv[2])
    st = run(sizes, n, only2=len(sys.argv) > 3)
    print('sizes', sizes, 'n', n, 'only c>=2' if len(sys.argv) > 3 else 'all')
    for k, v in st.items(): print('  %-45s %d' % (k, v))
