"""PROVE 2026-12-03 c2: computational checks of [S] and [LS] (see PREDICTION.md).

English coordinates (r, c): r = row index going DOWN, c = column index going right.
A filling is a dict {(r,c): value}. Skew shape lam/mu with partitions as tuples.
Our reading word (tex convention, French rows top->bottom, west->east) = English rows
BOTTOM->TOP, each left->right.  van Leeuwen's Semitic word = English rows top->bottom,
each right->left = the exact reverse.
"""
import itertools, sys
from collections import Counter

R, C, MAXN, ALPH = 4, 4, 6, 3


def partitions_in_box(rows, cols):
    def rec(k, maxpart):
        if k == rows:
            yield ()
            return
        for p in range(maxpart, -1, -1):
            for rest in rec(k + 1, p):
                yield (p,) + rest
    for p in rec(0, cols):
        yield p


def cells(lam, mu):
    return [(r, c) for r in range(len(lam)) for c in range(mu[r] if r < len(mu) else 0, lam[r])]


def is_ssyt(T):
    for (r, c), v in T.items():
        if (r, c + 1) in T and T[(r, c + 1)] < v:
            return False
        if (r + 1, c) in T and T[(r + 1, c)] <= v:
            return False
    return True


def ssyt(lam, mu, alph):
    cs = cells(lam, mu)
    cs.sort()
    out = []
    def rec(i, T):
        if i == len(cs):
            out.append(dict(T)); return
        r, c = cs[i]
        lo = 1
        if (r, c - 1) in T: lo = max(lo, T[(r, c - 1)])
        if (r - 1, c) in T: lo = max(lo, T[(r - 1, c)] + 1)
        for v in range(lo, alph + 1):
            T[(r, c)] = v; rec(i + 1, T); del T[(r, c)]
    rec(0, {})
    return out


def our_word_cells(T):
    return sorted(T, key=lambda rc: (-rc[0], rc[1]))


def semitic_cells(T):
    return sorted(T, key=lambda rc: (rc[0], -rc[1]))


def f_ours(T, i, lesion=False):
    """rightmost unmatched i; correct: an i matches an EARLIER unmatched i+1.
    lesion: an i matches a LATER i+1 (bracket reversed)."""
    order = our_word_cells(T)
    stack, unmatched = [], []
    for rc in order:
        v = T[rc]
        if not lesion:
            if v == i + 1: stack.append(rc)
            elif v == i:
                if stack: stack.pop()
                else: unmatched.append(rc)
        else:
            if v == i: stack.append(rc)
            elif v == i + 1 and stack: stack.pop()
    if lesion:
        unmatched = stack
    if not unmatched:
        return None
    rc = unmatched[-1]
    U = dict(T); U[rc] = i + 1
    if lesion and not is_ssyt(U):
        return None
    return U


def f_vl(T, i):
    """van Leeuwen Def 3.1.1 on the Semitic word: w = u i v, u anti-dominant for i
    (every suffix: #(i+1) >= #i), v dominant for i (every prefix: #i >= #(i+1))."""
    order = semitic_cells(T)
    w = [T[rc] for rc in order]
    hits = []
    for p, x in enumerate(w):
        if x != i: continue
        u, v = w[:p], w[p + 1:]
        ok = True
        bal = 0
        for y in reversed(u):
            bal += (y == i + 1) - (y == i)
            if bal < 0: ok = False; break
        if ok:
            bal = 0
            for y in v:
                bal += (y == i) - (y == i + 1)
                if bal < 0: ok = False; break
        if ok: hits.append(p)
    assert len(hits) <= 1, (T, i, hits)
    if not hits: return None
    U = dict(T); U[order[hits[0]]] = i + 1
    return U


def std(T):
    order = sorted(T, key=lambda rc: (T[rc], rc[1]))
    return {rc: k + 1 for k, rc in enumerate(order)}


def destd(P, weight_values):
    """weight_values: sorted list of values (multiset); label k -> weight_values[k-1]"""
    return {rc: weight_values[k - 1] for rc, k in P.items()}


def forward_slide(T, hole, tie='vertical'):
    T = dict(T); h = hole
    while True:
        right, below = (h[0], h[1] + 1), (h[0] + 1, h[1])
        cand = [x for x in (right, below) if x in T]
        if not cand: return T, h  # h is vacated (leaves the outer shape)
        if len(cand) == 2:
            a, b = T[right], T[below]
            if a < b: m = right
            elif b < a: m = below
            else: m = below if tie == 'vertical' else right
        else:
            m = cand[0]
        T[h] = T.pop(m); h = m


def reverse_slide(T, hole, tie='vertical'):
    T = dict(T); h = hole
    while True:
        left, above = (h[0], h[1] - 1), (h[0] - 1, h[1])
        cand = [x for x in (left, above) if x in T]
        if not cand: return T, h
        if len(cand) == 2:
            a, b = T[left], T[above]
            if a > b: m = left
            elif b > a: m = above
            else: m = above if tie == 'vertical' else left
        else:
            m = cand[0]
        T[h] = T.pop(m); h = m


def inner_corners(lam, mu):
    mu = list(mu) + [0] * (len(lam) - len(mu))
    out = []
    for r in range(len(mu)):
        if mu[r] > 0 and (r + 1 >= len(mu) or mu[r + 1] < mu[r]) and lam[r] > mu[r] - 1:
            # (r, mu[r]-1) removable from mu; need a filled cell to slide (lam/mu nonempty around is not required)
            out.append((r, mu[r] - 1))
    return out


def outer_cells(lam, rows):
    lam = list(lam) + [0] * (rows + 1 - len(lam))
    out = []
    for r in range(len(lam)):
        if (r == 0 or lam[r - 1] > lam[r]):
            out.append((r, lam[r]))
    return out


def shape_of(T):
    return frozenset(T)


def main():
    stats = Counter()
    shapes = []
    for lam in partitions_in_box(R, C):
        for mu in partitions_in_box(R, C):
            if all(m <= l for m, l in zip(mu, lam)):
                n = sum(lam) - sum(mu)
                if 1 <= n <= MAXN:
                    shapes.append((lam, mu))
    for lam, mu in shapes:
        for T in ssyt(lam, mu, ALPH):
            stats['tableaux'] += 1
            vals = sorted(T.values())
            # C0: our f_i == vL f_i
            for i in (1, 2):
                a, b = f_ours(T, i), f_vl(T, i)
                stats['C0'] += 1; stats['C0 ok'] += (a == b)
                if a is not None: stats['C0 defined'] += 1
                if a is not None: assert is_ssyt(a)
            P = std(T)
            moves = [('F', h) for h in inner_corners(lam, mu)] + \
                    [('R', h) for h in outer_cells(lam, R) if h[1] < C + 2]
            for kind, h in moves:
                slide = forward_slide if kind == 'F' else reverse_slide
                U, _ = slide(T, h)
                Q, _ = slide(P, h)
                stats['C1 ' + kind] += 1
                stats['C1 ok ' + kind] += (U == destd(Q, vals))
                assert is_ssyt(U)
                Ul, _ = slide(T, h, tie='horizontal')
                if Ul != U:
                    stats['L2 informative ' + kind] += 1
                stats['L2 ok ' + kind] += (Ul == destd(Q, vals))
                for i in (1, 2):
                    fa = f_ours(T, i)
                    fb = f_ours(U, i)
                    lhs = None if fa is None else slide(fa, h)[0]
                    stats['C2 ' + kind] += 1
                    stats['C2 ok ' + kind] += (lhs == fb)
                    if fa is not None: stats['C2 defined ' + kind] += 1
                    ga, gb = f_ours(T, i, lesion=True), f_ours(U, i, lesion=True)
                    if ga is not None or gb is not None:
                        lhs2 = None if ga is None else slide(ga, h)[0]
                        stats['L1 informative ' + kind] += 1
                        stats['L1 ok ' + kind] += (lhs2 == gb)
            # C3: full rectification in every order, |mu|<=3
            if sum(mu) <= 3:
                def rects(T, mu):
                    lamT = mu  # current inner shape as tuple
                    ics = inner_corners(lam, mu)
                    if not ics:
                        yield T; return
                    for h in ics:
                        U, _ = forward_slide(T, h)
                        mu2 = list(mu); mu2[h[0]] -= 1
                        mu2 = tuple(mu2)
                        yield from rects(U, mu2)
                for i in (1, 2):
                    fT = f_ours(T, i)
                    for path in itertools.product([0]):
                        pass
                    # enumerate orders jointly so the same order is applied to T and f_i T
                    def orders(mu):
                        ics = inner_corners(lam, mu)
                        if not ics:
                            yield []; return
                        for h in ics:
                            mu2 = list(mu); mu2[h[0]] -= 1
                            for rest in orders(tuple(mu2)):
                                yield [h] + rest
                    for od in orders(mu):
                        X = T
                        for h in od: X, _ = forward_slide(X, h)
                        Y = None
                        if fT is not None:
                            Y = fT
                            for h in od: Y, _ = forward_slide(Y, h)
                        stats['C3'] += 1
                        stats['C3 ok'] += (Y == f_ours(X, i))
    for k in sorted(stats):
        print(f'{k:24s} {stats[k]}')


if __name__ == '__main__':
    main()
