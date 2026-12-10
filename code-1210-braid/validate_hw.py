"""Validate the hw-only reduction used in braid.py, ON THE CASES WHERE BRAID FAILS.

The reduction: sigma_{B,C} is a crystal ISOMORPHISM B(x)C -> C(x)B, so both braid words are
crystal morphisms; two crystal morphisms agree on a connected component iff they agree at its
highest-weight element.  Hence hw elements suffice.

That is an argument, not a measurement, and the 12-09 lesson says to validate a reduced model
on the cases where the answer FAILS.  So: run the FULL crystal (not hw-only) on the three
mixed cases and check that agreement is CONSTANT ALONG EACH COMPONENT.  If some component
contains both an agreeing and a differing element, the reduction is wrong and the 38/160 is
not a valid summary.
"""
import sys, itertools
from collections import defaultdict
sys.path.insert(0, '/home/clio/projects/proofs/code-1112-Q585')
from crystal import *
from braid import sigma_at, word_of, shapes_of, braid_sides

def comp_rep(w, n):
    """canonical label of the connected component: its highest-weight word."""
    hw, _ = to_hw(w, n)
    return hw

for lam, mu, nu, n in [((2,1),(2,1),(1),3), ((2,1),(1,),(2,1),3), ((3,1),(2,),(1,),4)]:
    if isinstance(nu, int): nu = (nu,)
    tabs = [[read(T, s) for T in ssyt(s, n)] for s in (lam, mu, nu)]
    per_comp = defaultdict(lambda: [0, 0])
    tot = 0
    for wa, wb, wc in itertools.product(*tabs):
        st = [(lam, wa), (mu, wb), (nu, wc)]
        w = word_of(st)
        L, R = braid_sides(st, n)
        assert shapes_of(L) == (nu, mu, lam) and shapes_of(R) == (nu, mu, lam)
        key = comp_rep(w, n)
        per_comp[key][0 if word_of(L) == word_of(R) else 1] += 1
        tot += 1
    mixed = {k: v for k, v in per_comp.items() if v[0] and v[1]}
    nag = sum(1 for v in per_comp.values() if v[1] == 0)
    ndf = sum(1 for v in per_comp.values() if v[0] == 0)
    print('(lam,mu,nu)=%-22s n=%d  elements=%-5d components=%-4d'
          % (str((lam,mu,nu)), n, tot, len(per_comp)))
    print('    components where braid HOLDS throughout : %d' % nag)
    print('    components where braid FAILS throughout : %d' % ndf)
    print('    components MIXED (would REFUTE the hw reduction): %d  %s'
          % (len(mixed), 'OK' if not mixed else 'REDUCTION INVALID -> ' + str(list(mixed)[:3])))
