"""The grid  G(i,j) = shape( P( read(b)[N-i:] . v[:j] ) ),  0<=i<=N=|lam|, 0<=j<=M=|mu|.

Boundary conjecture:
  j=0 (bottom): chain of std(Can lam) = U_lam  (row superstandard)
  i=0 (left)  : chain of std(u_mu)   = U_mu
  i=N (right) : chain of std(beta_Q(b))        [true by definition of beta_Q]
  j=M (top)   : chain of std(beta_CM(b))       [KEY LEMMA]
Plus: G satisfies the jdt/RSK local rules, so the four edges are a switching square.
"""
import sys, collections
from core import *
from test2 import vword, beta_Q, super_std


def chain_to_skew(chain):
    """chain of shapes -> standard skew tableau (dict cell->index)"""
    T = {}
    for t in range(1, len(chain)):
        a, b2 = trim(chain[t - 1]), trim(chain[t])
        new = [cell for cell in skew_cells(b2, a)]
        assert len(new) == 1, (chain[t - 1], chain[t])
        T[new[0]] = t
    return T


def grid(b, lam, mu):
    wb = read_word(b); v = vword(mu)
    N, M = len(wb), len(v)
    G = {}
    for i in range(N + 1):
        for j in range(M + 1):
            P, _ = rsk(wb[N - i:] + v[:j])
            G[(i, j)] = shape_of({(r, c): 1 for r, row in enumerate(P)
                                  for c in range(len(row))})
    return G, N, M


def local_rule_ok(G, N, M):
    """backward jdt local rule: alpha = beta ^ gamma if beta != gamma;
    if beta == gamma then delta/beta is a box in row r and alpha = beta - box in row r-1."""
    bad = 0
    for i in range(1, N + 1):
        for j in range(1, M + 1):
            al, be, ga, de = G[(i - 1, j - 1)], G[(i - 1, j)], G[(i, j - 1)], G[(i, j)]
            if be != ga:
                pred = tuple(min(x, y) for x, y in zip(pad(be, 9), pad(ga, 9)))
                pred = trim(pred)
            else:
                r = rowdiff(be, de)
                if r == 0: pred = None
                else:
                    p = list(pad(be, 9)); p[r - 1] -= 1; pred = trim(tuple(p))
            if pred != al: bad += 1
    return bad


def pad(x, n):
    x = tuple(x)
    return x + (0,) * (n - len(x))


def rowdiff(a, b2):
    a, b2 = pad(a, 9), pad(b2, 9)
    d = [i for i in range(9) if b2[i] == a[i] + 1]
    assert len(d) == 1
    return d[0]        # 0-indexed row; returns 0 if the box is in row 0


def check(sizes, n, verbose=0):
    st = collections.Counter()
    for N0 in sizes:
        for a in range(1, N0):
            for lam in parts(a, n):
                Ulam = chain_to_skew([trim(tuple(min(lam[r], 10**9) for r in range(0)))] if False else
                                     [trim(tuple(list(lam[:k]) + ([j] if j else [])))
                                      for k in range(len(trim(lam)))
                                      for j in range(0, trim(lam)[k])] + [trim(lam)])
                for mu in parts(N0 - a, n):
                    for b, nu in hw_elements(lam, mu, n):
                        st['elems'] += 1
                        G, N, M = grid(b, lam, mu)
                        bottom = chain_to_skew([G[(i, 0)] for i in range(N + 1)])
                        left = chain_to_skew([G[(0, j)] for j in range(M + 1)])
                        right = {k: val - N for k, val in
                                 chain_to_skew([G[(N, j)] for j in range(M + 1)]).items()}
                        top = chain_to_skew([G[(i, M)] for i in range(N + 1)])
                        st['bottom==U_lam'] += (bottom == Ulam)
                        st['left==U_mu'] += (left == {(r, c): v for r, row in
                                                      enumerate(super_std(mu))
                                                      for c, v in enumerate(row)})
                        st['right==std(betaQ)'] += (
                            {k: v for k, v in chain_to_skew(
                                [G[(N, j)] for j in range(M + 1)]).items()}
                            == standardise(beta_Q(b, lam, mu)))
                        st['TOP==std(betaCM)'] += (top == standardise(
                            beta_cm(b, lam, mu, nu)))
                        st['local_rule'] += (local_rule_ok(G, N, M) == 0)
                        if verbose and top != standardise(beta_cm(b, lam, mu, nu)):
                            print('TOP MISMATCH', lam, mu, nu, b)
                            print('  top      ', sorted(top.items()))
                            print('  std(bCM) ', sorted(standardise(beta_cm(b, lam, mu, nu)).items()))
    return st


if __name__ == '__main__':
    hi = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    st = check(range(2, hi + 1), 4, verbose=int(sys.argv[2]) if len(sys.argv) > 2 else 0)
    for k, v in st.items(): print('  %-24s %d' % (k, v))
