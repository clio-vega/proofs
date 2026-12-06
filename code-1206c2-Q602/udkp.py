"""Q602 harness, written from Iwao arXiv:1803.06251 read FIRST-HAND
(library/sources/prove-20261206c2/src/e1/taquin-two-arxiv1.tex).

Conventions, with locators:
  * F^t_{i,j} = # boxes in rows 1..i of S^t indexed by a number <= j,
    "where an empty box is considered as a box indexed by 0"  (Thm, l.210-218).
    i >= 1, j >= 0.   F_{0,j} = 0.
  * jdt slide (App. A, l.1612-1616): compare the boxes BELOW and to the RIGHT of
    the hole, slide the SMALLER into the hole; on a TIE slide the box BELOW.
    Repeat until the hole reaches an outside corner.  The terminal cell is then
    deleted from the ambient diagram.
  * udKP (eq:udKP, l.201-204):
        F^t_{i,j} + F^{t+1}_{i,j+1}
          = max[ F^t_{i+1,j+1} + F^{t+1}_{i-1,j} , F^t_{i,j+1} + F^{t+1}_{i,j} ]
  * Q, W  (prop:change, l.273-274).

A skew tableau is represented as  Tab(outer, inner, entries)  with
  outer, inner : partitions (tuples, no trailing zeros), inner <= outer
  entries      : dict (r,c) -> positive int, 1-indexed, for cells of outer/inner
Cells of `inner` carry the value 0 implicitly.
"""
from itertools import product

# ---------------------------------------------------------------- partitions
def trim(l):
    l = tuple(l)
    while l and l[-1] == 0: l = l[:-1]
    return l

def part(l, i):
    """l_i for 1-indexed i; 0 out of range"""
    return l[i-1] if 1 <= i <= len(l) else 0

def cells(l):
    return [(r, c) for r in range(1, len(l)+1) for c in range(1, l[r-1]+1)]


class Tab:
    __slots__ = ('outer', 'inner', 'e')
    def __init__(self, outer, inner, e):
        self.outer = trim(outer); self.inner = trim(inner); self.e = dict(e)

    def val(self, r, c):
        """entry of cell (r,c); 0 on an inner (empty) cell; None if outside outer"""
        if not (1 <= r <= len(self.outer) and 1 <= c <= part(self.outer, r)):
            return None
        return self.e.get((r, c), 0)

    def maxent(self):
        return max(self.e.values()) if self.e else 0

    def check(self):
        """semistandard skew tableau: rows weakly increase, columns strictly increase"""
        if not all(part(self.inner, r) <= part(self.outer, r)
                   for r in range(1, len(self.outer)+1)): return False
        for i in range(len(self.outer)-1):
            if self.outer[i] < self.outer[i+1]: return False
        for i in range(len(self.inner)-1):
            if self.inner[i] < self.inner[i+1]: return False
        if set(self.e) != set(cells(self.outer)) - set(cells(self.inner)): return False
        for (r, c), v in self.e.items():
            if v < 1: return False
            right = self.val(r, c+1)
            if right is not None and right != 0 and right < v: return False
            down = self.val(r+1, c)
            if down is not None and down != 0 and down <= v: return False
            # a positive entry may never sit above an empty cell
            if down == 0: return False
            if right == 0: return False
        return True

    def lam(self, j):
        """lambda^(j) = Young diagram of cells with entry <= j   (j >= 0)"""
        rows = []
        for r in range(1, len(self.outer)+1):
            cnt = 0
            for c in range(1, part(self.outer, r)+1):
                if self.val(r, c) <= j: cnt += 1
            rows.append(cnt)
        return trim(rows)

    def F(self, i, j):
        """F_{i,j}; i >= 0, j >= 0"""
        if i <= 0: return 0
        L = self.lam(j)
        return sum(part(L, r) for r in range(1, i+1))


# ------------------------------------------------------------------ jdt slide
def inside_corners(T):
    """cells of inner that are corners of inner"""
    out = []
    mu = T.inner
    for r in range(1, len(mu)+1):
        c = mu[r-1]
        if part(mu, r+1) < c:            # nothing below
            out.append((r, c))           # nothing to the right by definition of row end
    return out


def slide(T, b, trace=False):
    """one jdt slide from inside corner b=(k,m).  Returns (newTab, holepath)."""
    e = dict(T.e)
    outer = list(T.outer)
    r, c = b
    path = [(r, c)]
    while True:
        down  = T.val(r+1, c) if (r+1 <= len(outer) and c <= part(tuple(outer), r+1)) else None
        right = e.get((r, c+1)) if (c+1 <= part(tuple(outer), r)) else None
        # a neighbour that is an inner (empty) cell cannot occur: the hole is the
        # unique empty cell on the frontier of the shrinking inner shape.  Guard:
        if down is not None and down == 0: down = None
        if right is not None and right == 0: right = None
        if down is None and right is None:
            break                                       # hole at an outside corner
        if right is None or (down is not None and down <= right):
            e[(r, c)] = e.pop((r+1, c)); r = r+1         # tie -> box BELOW (App. A)
        else:
            e[(r, c)] = e.pop((r, c+1)); c = c+1
        path.append((r, c))
    # delete the terminal cell from the ambient diagram
    outer[r-1] -= 1
    inner = list(T.inner); inner[b[0]-1] -= 1
    out = Tab(tuple(outer), tuple(inner), e)
    return (out, path) if trace else out


# ---------------------------------------------------------- udKP, Q, W, census
def udkp_at(A, B, i, j, variant='true'):
    """returns (lhs, rhs) of the tested identity at (i,j)"""
    lhs = A.F(i, j) + B.F(i, j+1)
    t1 = A.F(i+1, j+1) + B.F(i-1, j)
    t2 = A.F(i, j+1)   + B.F(i, j)
    if variant == 'true':      return lhs, max(t1, t2)
    if variant == 'swap':      return lhs, max(t2, t1)      # literally the same: see note
    if variant == 'min':       return lhs, min(t1, t2)
    if variant == 'shift':     return lhs, max(A.F(i+1, j+2) + B.F(i-1, j), t2)
    if variant == 'swapbr':    # swap WHICH tableau each max-branch reads
        return lhs, max(B.F(i+1, j+1) + A.F(i-1, j), t2)
    raise ValueError(variant)


def W_mat(T, d, N):
    return [[T.F(i, j) + T.F(i, j+1) - T.F(i-1, j) - T.F(i+1, j+1)
             for j in range(N+1)] for i in range(1, d+1)]


def Q_mat(A, B, d, N):
    return [[A.F(i, j) + B.F(i-1, j) - A.F(i-1, j) - B.F(i, j)
             for j in range(N+1)] for i in range(1, d+1)]
