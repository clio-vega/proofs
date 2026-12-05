"""(1) Tensor convention: our word crystal (crystal.py-free, re-typed signature rule) obeys HK l.811-820?
    HK: e_i(a (x) b) = e_i a (x) b iff eps_i(a) > phi_i(b), else a (x) e_i b.   Word convention a (x) b = read(a).read(b).
(2) Closed form of HK's P~ (l.1735, from Thm PakT hive of b):  #(1..i in row j of P~) = mu_{n-i+j} + #(letter n-i+j in rows 1..n-i of b)
    compared with t, where xi(b (x) u_mu) = c_lam (x) t.
(3) Lemma theta exhaustively on ALL elements (not just hw): C(x) == theta(xi(x)), theta(a (x) b) = xi b (x) xi a."""
import itertools, sys
from collections import Counter
from fresh import *

def sig(w, i):   # standard signature rule: i+1 = '(' , i = ')' reading left to right; unmatched ')'^eps... 
    # returns positions of unmatched i's and unmatched (i+1)'s after cancelling adjacent (i+1, i) pairs
    stack = []; un_i = []
    for p, x in enumerate(w):
        if x == i+1: stack.append(p)
        elif x == i:
            if stack: stack.pop()
            else: un_i.append(p)
    return un_i, stack          # unmatched i's (left part), unmatched (i+1)'s (right part)
def e(w, i):
    un_i, un_ip = sig(w, i)
    if not un_ip: return None
    w = list(w); w[un_ip[0]] = i; return tuple(w)
def f(w, i):
    un_i, un_ip = sig(w, i)
    if not un_i: return None
    w = list(w); w[un_i[-1]] = i+1; return tuple(w)
def eps(w, i): return len(sig(w, i)[1])
def phi(w, i): return len(sig(w, i)[0])

n = 3; st = Counter()
# (0) is our signature rule the one whose hw words are suffix-lattice?
for L in range(1, 6):
    for w in itertools.product(range(1, n+1), repeat=L):
        st['hw<->suffix-lattice agree'] += (all(e(w, i) is None for i in range(1, n)) == is_lattice_suffixes(w))
        st['words'] += 1
        for k in range(1, L):
            a, b = w[:k], w[k:]
            for i in range(1, n):
                ew = e(w, i)
                if ew is None: st['HK rule (e=0 both)'] += (e(a, i) is None and e(b, i) is None) or (eps(a,i) <= phi(b,i) and e(b,i) is None); continue
                hk_pred = (e(a, i) + b) if eps(a, i) > phi(b, i) else (a + e(b, i))
                st['HK tensor rule holds'] += ew == hk_pred; st['HK tensor rule tested'] += 1
print(dict(st))

st = Counter()
for N in range(2, 9):
    for nu in partitions(N, 4):
        for k in range(1, N):
            for mu in partitions(k, 4):
                if len(mu) > len(nu) or any(mu[i] > nu[i] for i in range(len(mu))): continue
                for lam in partitions(N-k, 4):
                    for A in [T for T in ssyt_skew(nu, mu, 4, lam) if is_LR(T)]:
                        nn = 4
                        b = beta_cm_inv(A, lam)
                        x = xi_word(read(b) + read(can(mu)), nn)
                        t = P_of(x[sum(lam):])
                        Rb = rows_of(b); mup = pad(mu, 2*nn+2)
                        ok = True
                        for i in range(1, nn+1):
                            for j in range(1, min(i, len(mu))+1):
                                s = nn-i+j
                                val = mup[s-1] + sum(1 for r in range(1, nn-i+1) for y in Rb.get(r-1, []) if y == s)
                                cnt = sum(1 for (r, c), v in t.items() if r == j-1 and v <= i)
                                ok &= val == cnt
                        st['closed-form P~ == t'] += ok; st['elems'] += 1
print(dict(st))
