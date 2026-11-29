"""Q601 pre-check (SymPy-free exact arithmetic; independent of all commutor code).
c^nu_{mu,mu}, d = <p2[s_mu], s_nu> via Murnaghan-Nakayama; eps2(nu) via domino removal on the diagram."""
from fractions import Fraction as Fr
from functools import lru_cache
from math import factorial
from collections import Counter
from itertools import product
def partitions(n, m=None):
    if m is None: m = n
    if n == 0: yield (); return
    for k in range(min(n, m), 0, -1):
        for r in partitions(n-k, k): yield (k,) + r
@lru_cache(None)
def chi(lam, rho):
    """Murnaghan-Nakayama via beta-numbers.  rho a tuple (any order)."""
    if not rho: return 1 if sum(lam) == 0 else 0
    r, rest = rho[0], rho[1:]
    L = len(lam); beta = [lam[i] + (L-1-i) for i in range(L)]; S = set(beta); tot = 0
    for b in beta:
        if b - r >= 0 and (b - r) not in S:
            sgn = (-1) ** sum(1 for c in beta if b - r < c < b)
            nb = sorted([c for c in beta if c != b] + [b - r], reverse=True)
            nl = tuple(x for x in (nb[i] - (L-1-i) for i in range(L)) if x > 0)
            tot += sgn * chi(nl, rest)
    return tot
def z(rho):
    out = 1
    for k, m in Counter(rho).items(): out *= k**m * factorial(m)
    return out
def cLR(mu, nu):
    n = sum(mu); tot = Fr(0)
    for r in partitions(n):
        for s in partitions(n):
            tot += Fr(chi(mu, r) * chi(mu, s), z(r) * z(s)) * chi(nu, tuple(sorted(r + s, reverse=True)))
    return tot
def dp2(mu, nu):
    n = sum(mu)
    return sum(Fr(chi(mu, r), z(r)) * chi(nu, tuple(2*x for x in r)) for r in partitions(n))
def eps2_all(nu):
    """All domino-removal orders on the diagram: returns the set of signs (-1)^{#vertical}, or {0} if stuck nonempty."""
    @lru_cache(None)
    def rec(lam):
        if not lam: return frozenset([1])
        out = set(); l = list(lam) + [0]
        for i in range(len(lam)):
            if l[i] - l[i+1] >= 2:                                 # horizontal domino at the end of row i
                nl = l[:]; nl[i] -= 2; out |= rec(tuple(x for x in nl if x > 0))
            if i+1 < len(lam) and l[i] == l[i+1] and l[i+1] > l[i+2]:  # vertical domino, rows i,i+1
                nl = l[:]; nl[i] -= 1; nl[i+1] -= 1; out |= {-s for s in rec(tuple(x for x in nl if x > 0))}
        return frozenset(out) if out else frozenset([0])
    return rec(tuple(nu))
def conj(l):
    return tuple(sum(1 for x in l if x > j) for j in range(l[0])) if l else ()
st = Counter(); rows = []
for k in range(1, 5):
    for mu in partitions(k):
        for nu in partitions(2*k):
            c = cLR(mu, nu); d = dp2(mu, nu); e = eps2_all(nu)
            st['P5 eps2 order-independent'] += (len(e) == 1); st['pairs'] += 1
            e = next(iter(e)) if len(e) == 1 else None
            ok1 = c.denominator == 1 and d.denominator == 1 and (c - d) % 2 == 0 and abs(d) <= c
            st[('P1 integral, parity, |d|<=c', ok1)] += 1
            if d != 0: st[('P2 sign d = eps2(nu)', (d > 0) == (e == 1) and e != 0)] += 1
            if e == 0: st[('P2 nonempty 2-core => d=0', d == 0)] += 1
            if c > 0: rows.append((mu, nu, int(c), int(d), int((c+d)/2), int((c-d)/2), e))
for k in range(1, 5):
    mu = (1,)*k; want = {conj((k+j, k-j)) for j in range(0, k+1, 2)}
    got = {nu for (m, nu, c, d, cp, cm, e) in rows if m == mu and cp > 0}
    st[('P3 closed form h2[e_k]', k, got == want and all(cp == 1 for (m, nu, c, d, cp, cm, e) in rows if m == mu and cp > 0))] += 1
# control: Littlewood-Richardson values by hand: c^{(2,1)}_{(1),(1)}... sizes: s1^2 = s2 + s11
st[('control s1^2 = s2+s11', (cLR((1,), (2,)), cLR((1,), (1, 1))) == (1, 1))] += 1
st[('control h2[s1]=s2: c(+) at (2)', [r for r in rows if r[0] == (1,) and r[1] == (2,)][0][4] == 1)] += 1
for kk in sorted(st, key=str): print(st[kk], kk)
print('\nmu, nu, c, d=c(+)-c(-), c(+), c(-), eps2(nu)  [multiplicity >= 2 rows]')
for r in rows:
    if r[2] >= 2: print(r)
print('\ndecisive:', [r for r in rows if r[0] == (2, 1) and r[1] == (3, 2, 1)])
# independent control: dimensions.  sum_nu c^nu_{mu mu} f^nu = (f^mu)^2 * binom(2k,k);  sum_nu d f^nu = chi of p2[s_mu] at 1^{2k} = 0 unless...
from math import comb
for k in range(1, 5):
    for mu in partitions(k):
        f = lambda l: chi(l, (1,)*sum(l))
        lhs = sum(r[2]*f(r[1]) for r in rows if r[0] == mu); rhs = f(mu)**2 * comb(2*k, k)
        st2 = ('dimension check', mu, lhs == rhs); print(st2)
