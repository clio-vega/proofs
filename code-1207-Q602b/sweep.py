"""PROVE 2026-12-07 c1, Q602b: the PER-SEND migration sweep.
For each board M and each sending order of nest A, walk M -> M.(c1->B) -> ... and test
  J1   g(M_c) = fslide(g(M), c)
  S    std(fslide(g,c)) = fslide(std g, c)            [one-step and ITERATED along the sweep]
  LR   rect(g) = Can(content g)
  udKP eq:udKP at every (i,j) for every consecutive pair of readouts
plus lesions.  All census numbers are MEASURED here, never quoted."""
import sys, copy
from collections import Counter
from boards import all_boards
from eng import *
from udkp import *

def syts(cells):
    cells = list(cells); n = len(cells); out = []
    def rec(P, k):
        if k > n: out.append(dict(P)); return
        for c in cells:
            if c in P: continue
            i, j = c
            if (i > 0 and (i-1, j) not in P) or (j > 0 and (i, j-1) not in P): continue
            P[c] = k; rec(P, k+1); del P[c]
    rec({}, 1); return out

def run(maxsize, rows=4, maxorders=None):
    st = Counter(); fails = []
    for lam, mu, nu, M0 in all_boards(maxsize, rows):
        nest0 = set(M0.nest[0]['pos'])
        orders = syts(nest0)
        if maxorders: orders = orders[:maxorders]
        for P in orders:
            order = sorted(P, key=lambda c: -P[c])     # decreasing P = valid sending order
            M = copy.deepcopy(M0); nest = set(nest0)
            g = g_of(M)
            st['sweeps'] += 1
            st['D0 semistandard'] += semistd(g)
            st['LR rect(g)=Can(content)'] += (rectify(g, nest) == can_tab(tuple(content_of(g))))
            G = std(g)
            Sprev = ftab(nest, g)
            imax = max(r for r, c in Sprev) + 2
            jmax = max(Sprev.values()) + 2
            FA = Fmat(Sprev, imax+1, jmax+1)
            for c in order:
                assert c in corners(nest), (nu, nest, c)
                pred, e = fslide(g, c)
                predG, eG = fslide(G, c)
                send(M, c); nest.discard(c)
                g2 = g_of(M); G2 = std(g2)
                st['J1 sends'] += 1
                ok = (g2 == pred); st['J1 g(M_c)=fslide(g,c)'] += ok
                st['S one-step std(fslide g)=fslide(std g)'] += (std(pred) == predG)
                st['S iterated std(g2)=fslide(std g1,c)'] += (G2 == predG)
                st['vac agrees (e==eG)'] += (e == eG)
                st['trivial slide (e==c)'] += (e == c)
                # reverse slide recovers g  (used in the cancellation lemma)
                st['rslide(fslide(g,c),e)==g'] += (rslide(pred, e)[0] == g and rslide(pred, e)[1] == c)
                # lesions on the dictionary
                others = [d for d in corners(nest | {c}) if d != c]
                if others:
                    st['L1 informative'] += 1
                    st['L1 wrong-corner matches'] += any(fslide(g, d)[0] == g2 for d in others)
                st['L2 informative'] += (g2 != g)
                st['L2 no-op matches'] += (g2 == g)
                # ---- udKP on the consecutive pair
                Snew = ftab(nest, g2)
                FB = Fmat(Snew, imax+1, jmax+1)
                for i, j, l, r in udkp_sites(FA, FB, imax, jmax):
                    st['udKP sites'] += 1
                    if l == r: st['udKP ok'] += 1
                    elif len(fails) < 4: fails.append(('udKP', lam, mu, nu, c, i, j, l, r))
                for i, j, l, r in udkp_sites_shift(FA, FB, imax, jmax):
                    st['L3 shift sites'] += 1; st['L3 shift ok'] += (l == r)
                FAn = Fmat_noempty(Sprev, imax+1, jmax+1); FBn = Fmat_noempty(Snew, imax+1, jmax+1)
                for i, j, l, r in udkp_sites(FAn, FBn, imax, jmax):
                    st['L4 noempty sites'] += 1; st['L4 noempty ok'] += (l == r)
                # W >= 0 and Q in {0,1} diagnostics for the per-send parametrisation
                W = Wmat(Sprev, imax, jmax)
                st['W sites'] += len(W); st['W>=0'] += sum(1 for v in W.values() if v >= 0)
                Q = Qmat(Sprev, Snew, imax, jmax)
                st['Q sites'] += len(Q); st['Q in {0,1}'] += sum(1 for v in Q.values() if v in (0, 1))
                g, G, Sprev, FA = g2, G2, Snew, FB
                if not ok and len(fails) < 4: fails.append(('J1', lam, mu, nu, c, sorted(g2.items()), sorted(pred.items())))
    return st, fails

if __name__ == '__main__':
    N = int(sys.argv[1]); rows = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    st, fails = run(N, rows)
    print("=== per-send sweep, |lam|,|mu| <= %d, <=%d rows" % (N, rows))
    for k in sorted(st): print("  %-44s %d" % (k, st[k]))
    for f in fails: print("FAIL", f)
