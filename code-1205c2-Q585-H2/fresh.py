"""H2 fresh harness (PROVE 2026-12-05 c2).  Imports NOTHING from code-1112*/ -- every object is rebuilt from the
definition printed in the cited source:

  * BK involution s_i, z_m, t_{r,m-r}: Pak-Vallejo math/0408171 tab7.tex l.1178-1229 (GT-pattern formula, literal).
  * zeta (tableau switching) = t~_{r,m-r}: PV Prop `switch` l.1259-1285.  rho_1(A) = B' where (A',B') = zeta(Can(mu), A):
    PV l.1414-1425.
  * xi (Schutzenberger) = z_m: PV Prop `evac` l.1247.  xi on a word = keep Q(w), replace P(w) by z_n(P(w))
    (coplacticity of crystal operators + xi on B(nu) = evacuation; classical).
  * HK commutor: sigma(b (x) c) = xi_{whole}(xi c (x) xi b): HK math/0408114 gfin.tex l.1088-1094.
  * Sigma_jdt: BSS switching as inward jdt slides, largest inner entry first (our switch.py's rule, re-typed here).

Word convention: an element b (x) c of B(lambda) (x) B(mu) is the word read(b).read(c), read = rows bottom->top,
left->right.  hw <=> every suffix is a lattice word (#i >= #(i+1)).
"""
import sys, itertools, time
from collections import Counter

INF = 10**9
ONLY2 = False

# ---------------------------------------------------------------- partitions / tableaux
def partitions(k, maxlen):
    def rec(k, mx, acc):
        if k == 0: yield tuple(acc); return
        if len(acc) == maxlen: return
        for p in range(min(k, mx), 0, -1): yield from rec(k-p, p, acc+[p])
    yield from rec(k, k, [])

def pad(p, L): return tuple(p) + (0,)*(L-len(p))
def trim(p): return tuple(x for x in p if x)

def skew_cells(outer, inner):
    inner = pad(inner, len(outer))
    return [(r, c) for r in range(len(outer)) for c in range(inner[r], outer[r])]

def ssyt_skew(outer, inner, m, content=None):
    """all SSYT of shape outer/inner in [m] (dict (r,c)->v); optional exact content."""
    cells = skew_cells(outer, inner); res = []
    def rec(k, T, cnt):
        if k == len(cells):
            if content is None or all(cnt[i] == (content[i-1] if i-1 < len(content) else 0) for i in range(1, m+1)):
                res.append(dict(T))
            return
        r, c = cells[k]; lo = 1
        if (r, c-1) in T: lo = max(lo, T[(r, c-1)])
        if (r-1, c) in T: lo = max(lo, T[(r-1, c)]+1)
        for v in range(lo, m+1):
            if content is not None and cnt[v] >= (content[v-1] if v-1 < len(content) else 0): continue
            T[(r, c)] = v; cnt[v] += 1
            rec(k+1, T, cnt)
            cnt[v] -= 1; del T[(r, c)]
    rec(0, {}, Counter()); return res

def rows_of(T):
    R = {}
    for (r, c), v in T.items(): R.setdefault(r, []).append((c, v))
    return {r: [v for _, v in sorted(x)] for r, x in R.items()}

def read(T):   # rows bottom -> top, left -> right
    R = rows_of(T); return tuple(v for r in sorted(R, reverse=True) for v in R[r])

def is_lattice_suffixes(w):
    cnt = Counter()
    for x in reversed(w):
        cnt[x] += 1
        if x > 1 and cnt[x] > cnt[x-1]: return False
    return True

def is_LR(T):  # reverse reading word (top->bottom, right->left) lattice  <=> read(T) suffixes lattice
    return is_lattice_suffixes(read(T))

def content(T, m):
    C = Counter(T.values()); return tuple(C[i] for i in range(1, m+1))

def can(shape):  # Can(mu) = u_mu
    return {(r, c): r+1 for r, l in enumerate(shape) for c in range(l)}

# ---------------------------------------------------------------- PV GT-pattern BK involutions
def gt(T, outer, inner, m):
    L = len(outer); inner = pad(inner, L); R = rows_of(T)
    a = [[0]*(m+1) for _ in range(L)]
    for i in range(L):
        row = R.get(i, [])
        for j in range(m+1): a[i][j] = inner[i] + sum(1 for v in row if v <= j)
    return a

def from_gt(a, outer, inner, m):
    L = len(outer); T = {}
    for i in range(L):
        for j in range(1, m+1):
            for c in range(a[i][j-1], a[i][j]): T[(i, c)] = j
    return T

def s_bk(T, r, outer, inner, m):
    """PV l.1185-1194 literally: b_{i,r} = min(a_{i,r+1}, a_{i-1,r-1}) + max(a_{i,r-1}, a_{i+1,r+1}) - a_{i,r}."""
    a = gt(T, outer, inner, m); L = len(outer)
    A = lambda i, j: (INF if i < 0 else (a[i][j] if i < L else 0))
    b = [row[:] for row in a]
    for i in range(L):
        b[i][r] = min(A(i, r+1), A(i-1, r-1)) + max(A(i, r-1), A(i+1, r+1)) - A(i, r)
    return from_gt(b, outer, inner, m)

def apply_word(T, seq, outer, inner, m):
    """seq written left-to-right as in PV (operators act on the left): apply rightmost first."""
    for r in reversed(seq): T = s_bk(T, r, outer, inner, m)
    return T

def z_seq(m):   # z_m = (s1)(s2 s1)...(s_{m-1}...s1)
    return [x for k in range(1, m) for x in range(k, 0, -1)]

def t_seq(r, m):  # t_{r,m-r} = (s_{m-r}..s_{m-1}) ... (s_2..s_{r+1}) (s_1..s_r)
    blocks = [list(range(j, j+r)) for j in range(1, m-r+1)]
    return [x for blk in reversed(blocks) for x in blk]

def xi_tab(T, outer, inner, m): return apply_word(T, z_seq(m), outer, inner, m)

# ---------------------------------------------------------------- switching, two ways
def zeta_pv(B, A, outer, mu0, pi, r, m, seq=None):
    """PV Prop switch: B in YT(pi/mu0, d) letters 1..r, A in YT(outer/pi, c) letters 1..m-r.
    Returns (A', B'), A' on sigma/mu0 content c, B' on outer/sigma content d."""
    U = dict(B); U.update({k: v+r for k, v in A.items()})
    U = apply_word(U, t_seq(r, m) if seq is None else seq, outer, mu0, m)
    Ap = {k: v for k, v in U.items() if v <= m-r}
    Bp = {k: v-(m-r) for k, v in U.items() if v > m-r}
    return Ap, Bp

def sigma_jdt(S, inner):
    """BSS switching of u_inner (inner, normal shape) with S (outer): inner entries largest first, equal entries
    right-to-left; each inner cell is filled by an inward jdt slide of S; vacated outer cell gets that inner entry."""
    S = dict(S)
    cells = sorted(can(inner).items(), key=lambda kv: (-kv[1], -kv[0][1]))
    out = {}
    for (r, c), lab in cells:
        hr, hc = r, c
        while True:
            Rt = S.get((hr, hc+1)); Dn = S.get((hr+1, hc))
            if Rt is None and Dn is None: break
            if Dn is not None and (Rt is None or Dn <= Rt):
                S[(hr, hc)] = Dn; del S[(hr+1, hc)]; hr += 1
            else:
                S[(hr, hc)] = Rt; del S[(hr, hc+1)]; hc += 1
        out[(hr, hc)] = lab
    return S, out

# ---------------------------------------------------------------- RSK and xi on words
def rsk(w):
    P, Q = [], []
    for t, x in enumerate(w, 1):
        r = 0
        while True:
            if r == len(P): P.append([x]); Q.append([t]); break
            row = P[r]; j = next((j for j, y in enumerate(row) if y > x), None)
            if j is None: row.append(x); Q[r].append(t); break
            row[j], x = x, row[j]; r += 1
    return P, Q

def inv_rsk(P, Q):
    P = [list(r) for r in P]; Q = [list(r) for r in Q]; N = sum(map(len, P)); w = [None]*N
    for t in range(N, 0, -1):
        r = next(r for r, row in enumerate(Q) if row and row[-1] == t)
        Q[r].pop(); x = P[r].pop()
        for rr in range(r-1, -1, -1):
            row = P[rr]; j = max(j for j, y in enumerate(row) if y < x)
            row[j], x = x, row[j]
        w[t-1] = x
        while P and not P[-1]: P.pop(); Q.pop()
    return tuple(w)

def rows_to_dict(P): return {(r, c): v for r, row in enumerate(P) for c, v in enumerate(row)}
def dict_to_rows(T):
    R = rows_of(T); return [R[r] for r in sorted(R)]

def xi_word(w, n):
    P, Q = rsk(w); sh = tuple(len(r) for r in P)
    Pd = xi_tab(rows_to_dict(P), sh, (), n)
    return inv_rsk(dict_to_rows(Pd), Q)

def P_of(w): return rows_to_dict(rsk(w)[0])

# ---------------------------------------------------------------- HK commutor (and lesions)
def hk(b, c, lam, mu, n, variant='hk'):
    """b in SSYT(lam), c in SSYT(mu), element b (x) c.  Returns (c', b') with C(b (x) c) = c' (x) b'."""
    xb = xi_tab(b, lam, (), n); xc = xi_tab(c, mu, (), n)
    if variant == 'hk':      w = read(xc) + read(xb)
    elif variant == 'noxi_c': w = read(c) + read(xb)          # lesion (a): drop xi on one factor
    elif variant == 'order':  w = read(xb) + read(xc)          # lesion (c): factors not transposed
    x = xi_word(w, n)
    k = sum(mu) if variant != 'order' else sum(lam)
    return P_of(x[:k]), P_of(x[k:])

# ---------------------------------------------------------------- the two dictionaries
def beta_cm(b, lam, mu, nu):
    """b in SSYT(lam), b (x) u_mu hw of weight nu  ->  LR tableau on nu/mu, content lam:
    row r of T has entry k+1 once for each letter r+1 in row k of b."""
    T = {}; mu = pad(mu, len(nu))
    Rb = rows_of(b)
    for r in range(len(nu)):
        vals = sorted(k+1 for k in Rb for y in Rb[k] if y == r+1)
        assert len(vals) == nu[r]-mu[r], (b, lam, mu, nu)
        for i, v in enumerate(vals): T[(r, mu[r]+i)] = v
    return T

def beta_cm_inv(T, lam):
    rows = {k: [] for k in range(len(lam))}
    for (r, c), v in T.items(): rows[v-1].append(r+1)
    return {(k, i): y for k in rows for i, y in enumerate(sorted(rows[k]))}

def beta_q(b, lam, mu):
    """Q-tableau of read(b).wu, wu = the word with P = u_mu and Q = row-superstandard U; entries > |b| relabelled
    by the row of (entry - |b|) in U.  LR tableau on nu/lam, content mu."""
    U = []; k = 1
    for l in mu: U.append(list(range(k, k+l))); k += l
    wu = inv_rsk(dict_to_rows(can(mu)), U)
    wb = read(b); m = len(wb)
    _, Q = rsk(wb + wu)
    rowU = {t: r for r, row in enumerate(U) for t in row}
    return {(r, c): rowU[t-m]+1 for r, row in enumerate(Q) for c, t in enumerate(row) if t > m}

# ---------------------------------------------------------------- census
def census(sizes, n, verbose=False):
    st = Counter()
    for N in sizes:
        for nu in partitions(N, n):
            for k in range(1, N):
                for mu in partitions(k, n):
                    if len(mu) > len(nu) or any(mu[i] > nu[i] for i in range(len(mu))): continue
                    for lam in partitions(N-k, n):
                        Ts = [T for T in ssyt_skew(nu, mu, n, lam) if is_LR(T)]
                        if not Ts: continue
                        st['cells'] += 1; st['c>=2 cells'] += len(Ts) >= 2
                        if ONLY2 and len(Ts) < 2: continue
                        for T in Ts:
                            st['elems'] += 1
                            b = beta_cm_inv(T, lam)
                            assert set(b) == set(can(lam)) and is_hw(read(b) + read(can(mu)))
                            assert beta_cm(b, lam, mu, nu) == T
                            # Sigma two ways
                            _, S_j = sigma_jdt(T, mu)
                            Ap, Bp = zeta_pv(can(mu), T, nu, (), mu, len(mu), len(mu)+len(lam))
                            st['P4 zeta_pv==sigma_jdt'] += Bp == S_j
                            st['PV rho1 well-def (A\'=Can(lam))'] += Ap == can(lam)
                            # HK commutor
                            cp, tail = hk(b, can(mu), lam, mu, n)
                            st['C tail = u_lam'] += tail == can(lam)
                            st['H2(CM) Sigma.bCM == bCM.C'] += S_j == beta_cm(cp, mu, lam, nu)
                            st['H2(Q)  Sigma.bQ  == bQ.C'] += sigma_jdt(beta_q(b, lam, mu), lam)[1] == beta_q(cp, mu, lam)
                            st['P3 bQ == Sigma.bCM'] += beta_q(b, lam, mu) == S_j
                            # lesions
                            for v in ('noxi_c', 'order'):
                                x1, x2 = hk(b, can(mu), lam, mu, n, v)
                                ok = (set(x1) == set(can(mu)) and x2 == can(lam) and S_j == safe_bcm(x1, mu, lam, nu)) \
                                    if v == 'noxi_c' else (set(x2) == set(can(mu)) and x1 == can(lam) and S_j == safe_bcm(x2, mu, lam, nu))
                                st['lesion %s passes' % v] += ok
                            r, m = len(mu), len(mu)+len(lam)
                            if m-r != r:
                                Ap2, Bp2 = zeta_pv(can(mu), T, nu, (), mu, r, m, seq=t_seq(m-r, m))
                                st['lesion t_{m-r,r} passes'] += Bp2 == S_j
                                st['lesion t_{m-r,r} eligible'] += 1
                            # P5: z_{l+k} = z_k t_{l,k} z_l on U = Can(mu) * (T+r)
                            U = dict(can(mu)); U.update({kk: v+r for kk, v in T.items()})
                            lhs = apply_word(U, z_seq(m), nu, (), m)
                            rhs = apply_word(U, z_seq(m-r) + t_seq(r, m) + z_seq(r), nu, (), m)
                            st['P5 (circledast)'] += lhs == rhs
    return st

def is_hw(w): return is_lattice_suffixes(w)

def safe_bcm(x, mu, lam, nu):
    try: return beta_cm(x, mu, lam, nu)
    except (AssertionError, KeyError): return None

if __name__ == '__main__':
    t0 = time.time()
    sizes = [int(x) for x in sys.argv[1].split(',')] if len(sys.argv) > 1 else [2, 3, 4, 5, 6]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    ONLY2 = len(sys.argv) > 3 and sys.argv[3] == 'c2'
    st = census(sizes, n)
    print('sizes', sizes, 'n', n)
    for k, v in st.items(): print('  %-40s %d' % (k, v))
    print('time %.0fs' % (time.time()-t0))
