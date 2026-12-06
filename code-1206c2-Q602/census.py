"""Census of udKP over one jdt slide, plus the two structural identities I derived by hand:
     (I1)  Q_{i,j} = [ r_j = i ]            where p_{s(j)} = (r_j,c_j) is the LAST hole-path
                                            cell lying in lambda^(j)(A)
     (I2)  r_{j+1} = r_j + [ W_{r_j,j}(A) = 0 ]
   and the reduced form of udKP
     (R)   Y - X = max( alpha^{(j+1)}_{i+1} - beta^{(j)}_i , 0 )
"""
import sys
from collections import Counter
from udkp import *

def partitions(n, maxparts=None, maxpart=None):
    out = []
    def rec(rem, mx, acc):
        if rem == 0: out.append(tuple(acc)); return
        if maxparts is not None and len(acc) == maxparts: return
        for x in range(min(rem, mx), 0, -1): rec(rem-x, x, acc+[x])
    rec(n, maxpart if maxpart else n, [])
    return out

def sub_partitions(nu):
    """all mu <= nu (contained), as partitions"""
    res = []
    def rec(r, prev, acc):
        if r > len(nu): res.append(trim(acc)); return
        for x in range(min(prev, nu[r-1]), -1, -1):
            rec(r+1, x, acc+[x])
    rec(1, 10**9, [])
    return res

def skew_ssyt(nu, mu, n):
    """all semistandard fillings of nu/mu with entries 1..n"""
    cl = [(r, c) for r in range(1, len(nu)+1)
          for c in range(part(mu, r)+1, nu[r-1]+1)]
    cl.sort()
    res = []
    def rec(k, e):
        if k == len(cl): res.append(dict(e)); return
        r, c = cl[k]
        lo = 1
        if (r, c-1) in e: lo = max(lo, e[(r, c-1)])
        if (r-1, c) in e: lo = max(lo, e[(r-1, c)]+1)
        elif c <= part(mu, r-1): lo = max(lo, 1)   # cell above is empty -> no constraint
        for v in range(lo, n+1):
            e[(r, c)] = v; rec(k+1, e); del e[(r, c)]
    rec(0, {})
    return res

def corner_rows(A, path):
    """r_j for j = 0..N, where N = maxent(A); r_j = row of the last path cell in lam^(j)(A)"""
    N = A.maxent()
    out = []
    for j in range(N+1):
        L = A.lam(j)
        s = -1
        for idx, (r, c) in enumerate(path):
            if c <= part(L, r): s = idx
            else: break
        assert s >= 0
        out.append(path[s])
    return out

def run(maxnu, n, verbose=False):
    cnt = Counter()
    per_ij = Counter(); per_ij_fail = Counter()
    fails = []
    for sz in range(1, maxnu+1):
        for nu in partitions(sz):
            for mu in sub_partitions(nu):
                if not mu: continue
                for e in skew_ssyt(nu, mu, n):
                    A = Tab(nu, mu, e)
                    if not A.check(): continue
                    cnt['tabs'] += 1
                    for b in inside_corners(A):
                        B, path = slide(A, b, trace=True)
                        cnt['slides'] += 1
                        assert B.check(), ('illegal B', nu, mu, e, b)
                        d = len(nu) + 2; N = A.maxent() + 2
                        # --- udKP census, per (i,j)
                        for i in range(1, d+1):
                            for j in range(0, N+1):
                                l, r = udkp_at(A, B, i, j)
                                per_ij[(i, j)] += 1
                                if l == r: cnt['udkp_ok'] += 1
                                else:
                                    cnt['udkp_bad'] += 1; per_ij_fail[(i, j)] += 1
                                    if len(fails) < 5: fails.append((nu, mu, dict(e), b, i, j, l, r))
                        # --- (I1) Q = indicator of corner rows
                        cr = corner_rows(A, path)
                        Nq = A.maxent()
                        Q = Q_mat(A, B, d, Nq)
                        ok1 = all(Q[i-1][j] == (1 if cr[j][0] == i else 0)
                                  for i in range(1, d+1) for j in range(Nq+1))
                        cnt['I1_ok' if ok1 else 'I1_bad'] += 1
                        # --- (I2) corner propagation
                        W = W_mat(A, d, Nq)
                        ok2 = True
                        for j in range(Nq):
                            rj = cr[j][0]
                            want = rj + (1 if W[rj-1][j] == 0 else 0)
                            if cr[j+1][0] != want: ok2 = False
                        cnt['I2_ok' if ok2 else 'I2_bad'] += 1
                        # --- r_0 = k  (free harness check)
                        cnt['r0_ok' if cr[0][0] == b[0] else 'r0_bad'] += 1
                        # --- W >= 0
                        cnt['Wnneg_ok' if all(x >= 0 for row in W for x in row) else 'Wnneg_bad'] += 1
    return cnt, per_ij, per_ij_fail, fails

if __name__ == '__main__':
    maxnu = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    cnt, per_ij, per_ij_fail, fails = run(maxnu, n)
    print('|nu| <= %d, entries 1..%d' % (maxnu, n))
    for k in sorted(cnt): print('  %-12s %d' % (k, cnt[k]))
    print('  distinct (i,j) sites tested: %d ; sites with >=1 failure: %d'
          % (len(per_ij), len(per_ij_fail)))
    if fails: print('  first failures:', fails)
