"""Fresh harness for Q585 target:  beta_Q(b) = Sigma(beta_CM(b)).

Written from the definitions in state/PROVE.md 2026-12-06 c1 (Def `objects` of
proofs/2026-12-05c2-Q585-H2-citation-chain.tex).  Shares NO code with
code-1112c2-Q585/ or code-1205c2-Q585-H2/.

Cells are (r, c) with r, c >= 0 (row 0 = top row).  Tableaux-on-shapes are dicts
cell -> entry.  Partitions are tuples with no trailing zeros.
"""

# ---------- partitions -------------------------------------------------------

def parts(m, k):
    """partitions of m into at most k parts, as tuples (no trailing zeros)"""
    out = []
    def rec(rem, mx, acc):
        if rem == 0:
            out.append(tuple(acc)); return
        if len(acc) == k: return
        for x in range(min(rem, mx), 0, -1):
            rec(rem - x, x, acc + [x])
    rec(m, m, [])
    return out


def trim(lam):
    lam = tuple(lam)
    while lam and lam[-1] == 0:
        lam = lam[:-1]
    return lam


def cells_of(lam):
    return [(r, c) for r, l in enumerate(lam) for c in range(l)]


def skew_cells(nu, mu):
    nu = trim(nu); mu = trim(mu)
    return [(r, c) for r, l in enumerate(nu)
            for c in range((mu[r] if r < len(mu) else 0), l)]


def shape_of(tab):
    """row lengths of a dict-tableau keyed by (r,c), assuming rows are prefixes"""
    if not tab: return ()
    rows = max(r for r, c in tab) + 1
    return trim(tuple(max((c for rr, c in tab if rr == r), default=-1) + 1
                      for r in range(rows)))


def is_partition(lam):
    return all(lam[i] >= lam[i + 1] for i in range(len(lam) - 1)) and all(x > 0 for x in lam)


# ---------- SSYT -------------------------------------------------------------

def ssyt(lam, n):
    """all semistandard tableaux of shape lam with entries in 1..n, as tuple of row tuples"""
    lam = trim(lam)
    if not lam: return [()]
    res = []
    def rec(r, rows):
        if r == len(lam):
            res.append(tuple(rows)); return
        L = lam[r]
        prev = rows[r - 1] if r > 0 else None
        def rowrec(c, cur):
            if c == L:
                rec(r + 1, rows + [tuple(cur)]); return
            lo = cur[-1] if cur else 1
            if prev is not None and c < len(prev):
                lo = max(lo, prev[c] + 1)
            for x in range(lo, n + 1):
                rowrec(c + 1, cur + [x])
        rowrec(0, [])
    rec(0, [])
    return res


def u_tab(mu):
    """Can(mu): row k (1-indexed) filled with k"""
    return tuple(tuple([r + 1] * l) for r, l in enumerate(trim(mu)))


def read_word(tab):
    """reading word: rows bottom to top, each left to right"""
    w = []
    for row in reversed(tab):
        w.extend(row)
    return w


def content(w, n=None):
    if n is None: n = max(w) if w else 0
    return tuple(sum(1 for x in w if x == i + 1) for i in range(n))


def is_hw(w, n):
    """every suffix is a lattice word: for all suffixes s and all i, #(i+1) in s <= #i in s"""
    cnt = [0] * (n + 2)
    for x in reversed(w):
        cnt[x] += 1
        for i in range(1, n):
            if cnt[i + 1] > cnt[i]:
                return False
    return True


# ---------- RSK --------------------------------------------------------------

def rsk(w):
    """row insertion.  returns (P, Q) as lists of lists; Q standard."""
    P, Q = [], []
    for t, x in enumerate(w, start=1):
        r = 0
        while True:
            if r == len(P):
                P.append([x]); Q.append([t]); break
            row = P[r]
            # leftmost entry strictly greater than x
            j = None
            for i, y in enumerate(row):
                if y > x:
                    j = i; break
            if j is None:
                row.append(x); Q[r].append(t); break
            row[j], x = x, row[j]
            r += 1
    return [list(r) for r in P], [list(r) for r in Q]


def insertion_cells(w):
    """cell (r,c) created at each step of rsk(w)"""
    _, Q = rsk(w)
    pos = {}
    for r, row in enumerate(Q):
        for c, t in enumerate(row):
            pos[t] = (r, c)
    return [pos[t] for t in range(1, len(w) + 1)]


# ---------- the three objects ------------------------------------------------

def beta_cm(b, lam, mu, nu):
    """beta_CM(b) on nu/mu: row r contains entry k once per letter r in row k of b."""
    nu = trim(nu); mu = trim(mu)
    T = {}
    for r in range(len(nu)):
        start = mu[r] if r < len(mu) else 0
        entries = []
        for k, row in enumerate(b, start=1):
            entries.extend([k] * sum(1 for x in row if x == r + 1))
        entries.sort()
        assert len(entries) == nu[r] - start, (b, lam, mu, nu, r, entries)
        for i, e in enumerate(entries):
            T[(r, start + i)] = e
    return T


def beta_q(b, lam, mu, word=None):
    """beta_Q(b) on nu/lam, via w = read(b).v.  v = read(u_mu) by default (the
    brief's literal definition); relabel |lam|+t by 1 + (row of t in Q(v))."""
    lam = trim(lam); mu = trim(mu)
    wb = read_word(b); m = len(wb)
    v = read_word(u_tab(mu)) if word is None else list(word)
    P, Q = rsk(wb + v)
    _, Qv = rsk(v)
    rowof = {t: r for r, row in enumerate(Qv) for t in row}
    return {(r, c): rowof[t - m] + 1
            for r, row in enumerate(Q) for c, t in enumerate(row) if t > m}


def std_order(T):
    """cells of a semistandard dict-tableau in standardisation order:
    increasing entry, ties by increasing column."""
    return sorted(T, key=lambda rc: (T[rc], rc[1], rc[0]))


def standardise(T):
    return {rc: i + 1 for i, rc in enumerate(std_order(T))}


# ---------- jeu de taquin ----------------------------------------------------

def slide_in(T, cell, tie='below'):
    """inward jdt slide of dict-tableau T into the empty cell `cell`
    (which must be an inner corner).  Returns (newT, vacated_outer_cell).
    The hole takes the smaller of its right and below neighbours; tie -> below."""
    T = dict(T); r, c = cell
    while True:
        R = T.get((r, c + 1)); D = T.get((r + 1, c))
        if R is None and D is None:
            return T, (r, c)
        if D is not None and (R is None or D < R or (D == R and tie == 'below')):
            T[(r, c)] = D; del T[(r + 1, c)]; r += 1
        else:
            T[(r, c)] = R; del T[(r, c + 1)]; c += 1


def slide_out(T, cell, inner):
    """outward jdt slide of dict-tableau T into the empty cell `cell` (an outer
    corner).  `inner` = set of cells already vacated (plus nothing else) -- the
    hole stops when its left and above neighbours are both absent from T.
    Returns (newT, vacated_inner_cell)."""
    T = dict(T); r, c = cell
    while True:
        L = T.get((r, c - 1)) if c > 0 else None
        U = T.get((r - 1, c)) if r > 0 else None
        if L is None and U is None:
            return T, (r, c)
        if L is not None and (U is None or L > U):
            T[(r, c)] = L; del T[(r, c - 1)]; c -= 1
        else:
            T[(r, c)] = U; del T[(r - 1, c)]; r -= 1


def sigma(T, mu, tie='below', order='std'):
    """Def `objects` (Sigma).  T in LR(nu/mu; lam) given as dict on nu/mu.
    Process cells of mu by decreasing u_mu entry (= decreasing row), equal
    entries right to left; inward-slide T into each; label the vacated outer
    cell with the u_mu entry (= row index + 1)."""
    mu = trim(mu)
    cells = cells_of(mu)
    if order == 'std':
        cells.sort(key=lambda rc: (-rc[0], -rc[1]))      # row desc, col desc
    elif order == 'rev':                                  # lesion: increasing order
        cells.sort(key=lambda rc: (rc[0], rc[1]))
    elif order == 'col':                                  # lesion: column order
        cells.sort(key=lambda rc: (-rc[1], -rc[0]))
    out = {}
    for cell in cells:
        T, vac = slide_in(T, cell, tie=tie)
        out[vac] = cell[0] + 1
    return out


def sigma_out(L, lam):
    """van Leeuwen SLC B41b Prop 3.2.1 form: outward-slide Can(lam) into the
    cells of nu/lam in order of increasing entries of L, ties left to right.
    Returns (result on nu/mu, list of vacated cells in order)."""
    lam = trim(lam)
    X = {(r, c): r + 1 for r, l in enumerate(lam) for c in range(l)}
    vac = []
    for cell in std_order(L):
        X, d = slide_out(X, cell, None)
        vac.append(d)
    return X, vac


# ---------- the hypothesis set ----------------------------------------------

def hw_elements(lam, mu, n):
    """all b in SSYT(lam) (entries <= n) with b (x) u_mu highest weight;
    yields (b, nu)."""
    vu = read_word(u_tab(mu))
    for b in ssyt(lam, n):
        w = read_word(b) + vu
        if is_hw(w, n):
            yield b, trim(content(w, n))
