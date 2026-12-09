"""Tie-break lesion census for lem:corner / lem:remove (Q602).

Columns 0-indexed, rows 1..n; row 0 is the virtual row (width w[1], entries 0).
Mirrors TworowD4Kernel.Q602Interleave.rowLen and .Q602Remove.stepCell exactly.

Question: state/LEAN.md §3 pre-registered that flipping the tie-break
(D<=R -> D<R) breaks lem:corner.  Q602Corner.out_of_step_lesion PROVES it does
not.  This census (a) confirms that on instances, (b) prints the eligibility
count (slides containing a tie), and (c) locates where the tie-break IS
load-bearing by testing the NEXT link, lem:remove's beta identity.
"""
from itertools import product
from collections import Counter

MAXV = 4

def partitions(maxrows, maxpart):
    out = []
    def rec(acc, cap):
        if acc:
            out.append(tuple(acc))
        if len(acc) == maxrows:
            return
        for p in range(cap, 0, -1):
            rec(acc + [p], p)
    rec([], maxpart)
    return out

def rowlen(w, A, r, j):
    return sum(1 for c in range(w[r]) if A[r][c] <= j)

def stepcell(w, A, x, ties_down):
    r, c = x
    dok = c < w.get(r + 1, 0)
    rok = c + 1 < w[r]
    if dok and rok:
        D, R = A[r + 1][c], A[r][c + 1]
        go_down = (D <= R) if ties_down else (D < R)
        return (r + 1, c) if go_down else (r, c + 1)
    if dok:
        return (r + 1, c)
    if rok:
        return (r, c + 1)
    return None

def path(w, A, p0, ties_down):
    p = [p0]
    while True:
        q = stepcell(w, A, p[-1], ties_down)
        if q is None:
            return p
        p.append(q)

def cellmem(w, A, j, x):
    r, c = x
    return c < w.get(r, 0) and A[r][c] <= j

def fillings(nu, mu):
    """All def:tab fillings of nu/mu with entries in 1..MAXV.
    rows weakly increasing; columns strictly increasing among positive values."""
    n = len(nu)
    cells = [(r, c) for r in range(1, n + 1) for c in range(nu[r - 1])
             if c >= (mu[r - 1] if r - 1 < len(mu) else 0)]
    A = {0: [0] * nu[0]}
    for r in range(1, n + 1):
        A[r] = [0] * nu[r - 1]
    res = []
    def rec(i):
        if i == len(cells):
            res.append({r: list(v) for r, v in A.items()})
            return
        r, c = cells[i]
        for v in range(1, MAXV + 1):
            if c > 0 and A[r][c - 1] > v:
                continue
            if r > 1 and c < nu[r - 2] and A[r - 1][c] > 0 and A[r - 1][c] >= v:
                continue
            A[r][c] = v
            rec(i + 1)
            A[r][c] = 0
    rec(0)
    return res

def inside_corners(mu):
    out = []
    for k in range(1, len(mu) + 1):
        m = mu[k - 1]
        below = mu[k] if k < len(mu) else 0
        if m >= 1 and below < m:
            out.append((k, m - 1))   # 0-indexed column of the last mu-cell
    return out

stats = Counter()
shape = Counter()
examples = {}

for nu in partitions(3, 3):
    w = {0: nu[0]}
    for r in range(1, len(nu) + 1):
        w[r] = nu[r - 1]
    for mu in partitions(3, 3):
        if len(mu) > len(nu) or any(mu[i] > nu[i] for i in range(len(mu))):
            continue
        for A in fillings(nu, mu):
            # def:tab sanity: lambda^(0) = mu
            if any(rowlen(w, A, r, 0) != (mu[r - 1] if r - 1 < len(mu) else 0)
                   for r in range(1, len(nu) + 1)):
                continue
            for p0 in inside_corners(mu):
                if A[p0[0]][p0[1]] != 0:
                    continue
                for ties_down in (True, False):
                    tag = "down" if ties_down else "LESION"
                    p = path(w, A, p0, ties_down)
                    L = len(p) - 1
                    # eligibility: does a tie occur anywhere on this slide?
                    tie = False
                    for s in range(L):
                        r, c = p[s]
                        if c < w.get(r + 1, 0) and c + 1 < w[r] and A[r + 1][c] == A[r][c + 1]:
                            tie = True
                    # the tie that lem:corner's proof would consume: at s(j)
                    stats[(tag, "slides")] += 1
                    if tie:
                        stats[(tag, "slides_with_tie")] += 1
                    # --- lem:corner, every j in the chain ---
                    for j in range(0, MAXV + 1):
                        sj = max(s for s in range(L + 1) if A[p[s][0]][p[s][1]] <= j)
                        rj, cj = p[sj]
                        ok_d = not cellmem(w, A, j, (rj + 1, cj))
                        ok_r = not cellmem(w, A, j, (rj, cj + 1))
                        ok_e = rowlen(w, A, rj, j) == cj + 1
                        key = (tag, "corner_ok" if (ok_d and ok_r and ok_e) else "corner_FAIL")
                        stats[key] += 1
                        if tie:
                            stats[(tag, "corner_" + ("ok" if (ok_d and ok_r and ok_e)
                                                     else "FAIL") + "_eligible")] += 1
                        if not (ok_d and ok_r and ok_e):
                            shape[(tag, ok_d, ok_r, ok_e)] += 1
                            examples.setdefault((tag, ok_d, ok_r, ok_e),
                                                (nu, mu, {r: A[r] for r in A}, p0, j, p))
                    # --- lem:remove's beta identity, the NEXT link ---
                    pL = p[L]
                    w2 = dict(w)
                    w2[pL[0]] = pL[1]          # nu' = nu minus p_L (p_L is last in its row)
                    B = {r: list(A[r]) for r in A}
                    for s in range(L):
                        B[p[s][0]][p[s][1]] = A[p[s + 1][0]][p[s + 1][1]]
                    for j in range(0, MAXV + 1):
                        sj = max(s for s in range(L + 1) if A[p[s][0]][p[s][1]] <= j)
                        rj = p[sj][0]
                        good = all(rowlen(w2, B, i, j) + (1 if rj == i else 0)
                                   == rowlen(w, A, i, j)
                                   for i in range(1, len(nu) + 1))
                        stats[(tag, "remove_ok" if good else "remove_FAIL")] += 1
                        if tie:
                            stats[(tag, "remove_" + ("ok" if good else "FAIL")
                                   + "_eligible")] += 1

print("=== census: nu with <=3 rows, parts <=3; entries 1..%d ===" % MAXV)
for k in sorted(stats, key=lambda t: (t[0], t[1])):
    print("  %-7s %-26s %d" % (k[0], k[1], stats[k]))
print()
print("=== lem:corner failure shape (ok_down, ok_right, ok_eq) ===")
if not shape:
    print("  NO FAILURES UNDER EITHER TIE-BREAK")
for k, v in sorted(shape.items()):
    print("  ", k, v)
    print("     example:", examples[k])
