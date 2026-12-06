"""One-step structure of the outward-slide chain.

For each b and each t: record
  c_t  = t-th insertion cell       d_t = vacated cell
  path = hole path (c_t -> d_t),   x_i = entries moved DOWN from row i-1 into row i
  b^(t) = tableau of shape lam whose content matrix is the transpose of X_t's row matrix
and check  b^(t) = b^(t-1) with the letter i in row x_i raised to i+1, for i = p+1..q.
"""
import sys, collections
from core import *
from test2 import vword, beta_Q, Uorder


def slide_out_path(T, cell):
    T = dict(T); r, c = cell; path = [cell]; moved = {}
    while True:
        L = T.get((r, c - 1)) if c > 0 else None
        U = T.get((r - 1, c)) if r > 0 else None
        if L is None and U is None:
            return T, (r, c), path, moved
        if L is not None and (U is None or L > U):
            T[(r, c)] = L; del T[(r, c - 1)]; c -= 1
        else:
            moved[r] = U          # entry moved from row r-1 down into row r
            T[(r, c)] = U; del T[(r - 1, c)]; r -= 1
        path.append((r, c))


def mat_to_tab(X, lam):
    """tableau of shape lam whose content matrix is the transpose of X's row matrix"""
    lam = trim(lam)
    rows = {k: [] for k in range(len(lam))}
    for (r, c), val in X.items():
        rows[val - 1].append(r + 1)
    out = []
    for k in range(len(lam)):
        rr = sorted(rows[k])
        if len(rr) != lam[k]: return None
        out.append(tuple(rr))
    return tuple(out)


def is_ssyt(b):
    for row in b:
        if any(row[i] > row[i + 1] for i in range(len(row) - 1)): return False
    for r in range(len(b) - 1):
        for c in range(len(b[r + 1])):
            if b[r][c] >= b[r + 1][c]: return False
    return True


def chain(b, lam, mu, nu):
    v = vword(mu); wb = read_word(b)
    ins = insertion_cells(wb + v)[len(wb):]
    X = {(r, c): r + 1 for r, l in enumerate(trim(lam)) for c in range(l)}
    rec = []
    for t, cell in enumerate(ins, start=1):
        Xn, d, path, moved = slide_out_path(X, cell)
        rec.append(dict(t=t, c=cell, d=d, path=path, moved=moved,
                        bprev=mat_to_tab(X, lam), bnew=mat_to_tab(Xn, lam)))
        X = Xn
    return rec, X


def check(sizes, n, verbose=0):
    st = collections.Counter()
    for N in sizes:
        for a in range(1, N):
            for lam in parts(a, n):
                for mu in parts(N - a, n):
                    for b, nu in hw_elements(lam, mu, n):
                        rec, X = chain(b, lam, mu, nu)
                        st['elems'] += 1
                        st['final=bCM'] += (X == beta_cm(b, lam, mu, nu))
                        for R in rec:
                            st['steps'] += 1
                            q, p = R['c'][0], R['d'][0]
                            st['q>=p'] += (q >= p)
                            st['q==p+1'] += (q == p + 1)
                            st['q==p'] += (q == p)
                            st['rows_of_moved==p+1..q'] += (
                                sorted(R['moved']) == list(range(p + 1, q + 1)))
                            st['moved_strictly_incr'] += all(
                                R['moved'][i] < R['moved'][i + 1]
                                for i in range(p + 1, q))
                            # predicted b'' from b' and the moved entries
                            bp = R['bprev']; bn = R['bnew']
                            st['bprev_ssyt'] += (bp is not None and is_ssyt(bp))
                            st['bnew_ssyt'] += (bn is not None and is_ssyt(bn))
                            if bp is not None and bn is not None:
                                pred = [list(r) for r in bp]
                                ok = True
                                for i in sorted(R['moved']):
                                    k = R['moved'][i] - 1      # row of b' (0-indexed)
                                    if i in pred[k]: pred[k][pred[k].index(i)] = i + 1
                                    else: ok = False
                                pred = tuple(tuple(sorted(r)) for r in pred)
                                st['RAISE_RULE'] += (ok and pred == bn)
                            if verbose and q != p + 1:
                                print(' q!=p+1:', lam, mu, nu, b, R['t'], R['c'], R['d'])
    return st


if __name__ == '__main__':
    a = sys.argv[1] if len(sys.argv) > 1 else '7'
    st = check(range(2, int(a) + 1), 4)
    for k, v in st.items(): print('  %-28s %d' % (k, v))
