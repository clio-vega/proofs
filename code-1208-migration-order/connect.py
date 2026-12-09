"""The reduction of Conjecture D to a LOCAL statement.

Route 3 (reversal) is Purbhoo's own proof of his Theorem 2 (l.791 verbatim: "It is clear
that the journey of each rhombus is invertible ... Since migration preserves the standard
order, performing the inverse migration will send the rhombi back in the correct order").
That last step needs the forward order to BE the standard order -- reverse.py measures that
sigma^rev is the prescribed backward order on 100/100 standard pairs and 0/8 non-standard
ones.  So Route 3 cannot close Conjecture D.

This script tests the replacement.  Put a graph structure on the class
    S(M) = { legal orders of nest A's flock that are FLOCK and SOP }
with an edge sigma -- sigma' whenever sigma' is sigma with two ADJACENT sends transposed
(and both are in S(M)).  Then:

  (L)  local diamond:  an edge of this graph never changes the readout;
  (C)  connectivity:   every component of S(M) contains the standard order.

(L) + (C)  ==>  Conjecture D.  (C) is the new content: it is what makes a purely local
lemma sufficient, and it is a finite combinatorial statement about the class, independent
of the engine's tie-break rule.  (L) is then a two-send analysis -- the thing sec:gap asked
for -- with the hypothesis "both endpoints FLOCK+SOP" attached.
"""
import sys, copy, itertools
from collections import Counter, defaultdict
sys.path.insert(0, '/home/clio/projects/proofs/code-1207-Q602b')
from boards import all_boards
from eng import *
from flock import box_of, induced, unit_dir, is_lr
from migrate import Board
from allorders import unique_flock
from verify import std_pres, run_order


def run(maxsize, rows=4, maxflock=6):
    st = Counter(); bad = []; comps = Counter()
    sizes = Counter(); diam = Counter(); fsz = Counter()
    for bidx, (lam, mu, nu, M0) in enumerate(all_boards(maxsize, rows)):
        E, N = M0.nest[0]['u'], M0.nest[0]['w']
        flock = unique_flock(copy.deepcopy(M0), 0, E, N)
        if len(flock) > maxflock: continue
        bx = {t: box_of(M0, 0, M0.tiles[t][1], E, N) for t in flock}
        gA = {bx[t]: flock[t] for t in flock}
        stdorder = tuple(reversed(sorted(flock, key=lambda t: (flock[t], bx[t][0]))))
        st['boards'] += 1
        S = {}                      # perm -> readout
        LEG = {}
        for perm in itertools.permutations(sorted(flock)):
            r = run_order(M0, perm, flock, bx, E, N)
            if r is None: continue
            ro = tuple(sorted(r['boxes'].items()))
            LEG[perm] = ro
            if r['lr'] and std_pres(r['match'], gA, 0): S[perm] = ro
        st['legal'] += len(LEG); st['FLOCK+SOP'] += len(S)
        assert stdorder in S, (bidx, 'std not FLOCK+SOP')
        # --- graph on S by adjacent transposition
        adj = {p: set() for p in S}
        for p in S:
            for k in range(len(p) - 1):
                q = list(p); q[k], q[k+1] = q[k+1], q[k]; q = tuple(q)
                if q in S: adj[p].add(q); adj[q].add(p)
                st['edges (both FLOCK+SOP), counted twice' ] += (q in S)
                if q in S:
                    st['(L) edge preserves readout'] += (S[p] == S[q])
                    if S[p] != S[q]: bad.append(('L', lam, mu, nu, bidx, p, q))
                # diagnostic: adjacent transposition leaving the class
                elif q in LEG: st['adjacent transposition legal but LEAVES FLOCK+SOP'] += 1
                else: st['adjacent transposition ILLEGAL'] += 1
        # --- components
        seen = set(); ncomp = 0; stdcomp = None
        for p in S:
            if p in seen: continue
            ncomp += 1; stack = [p]; comp = set()
            while stack:
                x = stack.pop()
                if x in comp: continue
                comp.add(x); stack.extend(adj[x] - comp)
            seen |= comp
            if stdorder in comp: stdcomp = comp
        st['  components of S(M)'] += ncomp
        comps[ncomp] += 1
        st['boards where S(M) is CONNECTED'] += (ncomp == 1)
        st['boards where S(M) is DISCONNECTED  <-- (C) fails'] += (ncomp > 1)
        st['  orders in the std component'] += len(stdcomp)
        st['  orders NOT reachable from std  <-- (C) fails on these'] += len(S) - len(stdcomp)
        if ncomp > 1:
            bad.append(('C', lam, mu, nu, bidx, len(S), ncomp, sorted(set(S) - stdcomp)))
        # how far is the farthest FLOCK+SOP order from std, in the graph?
        dist = {stdorder: 0}; fr = [stdorder]
        while fr:
            nf = []
            for x in fr:
                for y in adj[x]:
                    if y not in dist: dist[y] = dist[x] + 1; nf.append(y)
            fr = nf
        sizes[len(S)] += 1; fsz[len(flock)] += 1
        if len(S) > 1:
            st['  max graph distance from std (summed over boards)'] += max(dist.values())
            diam[max(dist.values())] += 1
    return st, bad, comps, sizes, diam, fsz


if __name__ == '__main__':
    ms = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    mf = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    st, bad, comps, sizes, diam, fsz = run(ms, 4, mf)
    print('### SCOPE maxsize=%d maxflock=%d rows<=4   reproduce: python3 connect.py %d %d'
          % (ms, mf, ms, mf))
    for k in sorted(st): print('  %-62s %d' % (k, st[k]))
    print('  component-count distribution: %s' % dict(comps))
    print('  |S(M)| distribution (boards per class size): %s' % dict(sorted(sizes.items())))
    print('  graph eccentricity of std, boards with |S|>1: %s' % dict(sorted(diam.items())))
    print('  flock-size distribution (boards): %s' % dict(sorted(fsz.items())))
    print('  SCOPE CAVEAT: (C) is only informative where |S(M)| >= 3; boards with |S|>=3 = %d'
          % sum(v for k, v in sizes.items() if k >= 3))
    print('\n### violations: %d' % len(bad))
    for x in bad[:10]: print('   %s' % (x,))
