"""Which (orientation sign, compass direction) pairs for nest C's flock land in nest A,
and is the readout an LR tableau in each case?  Purbhoo 0705.1184 Table 1 (purbhoo.txt
l.639-643) asserts all FOUR orientation variants of the migration bijection give
LR-tableaux; Prop 5.1 (l.829-836) pairs (E_A,N_A) with A->B and -(E_A,N_A) with A->C."""
import sys, copy
from collections import Counter
from boards import all_boards
from eng import *

st = Counter()
for lam, mu, nu, M0 in all_boards(int(sys.argv[1])):
    nest = set(M0.nest[0]['pos'])
    for sgn in (1, -1):
        for dirn in 'NESW':
            b = copy.deepcopy(M0); u, w = b.nest[2]['u'], b.nest[2]['w']
            E_ = tuple(sgn*a for a in u); N_ = tuple(sgn*a for a in w)
            try:
                fl = unique_flock(b, 2, E_, N_)
                dst, out, fr, boxes, s = migrate_flock(b, 2, fl, E_, N_, dirn)
            except Exception as ex:
                st['(%+d,%s) stuck/err' % (sgn, dirn)] += 1; continue
            st['(%+d,%s) lands in %d' % (sgn, dirn, dst)] += 1
            if dst != 0: continue
            g = {ij: out[t] for ij, t in b.nest[0]['pos'].items() if t in out}
            if not g: continue
            ok = semistd(g) and (not nest & set(g)) and Board.is_ideal(nest | set(g))
            st['(%+d,%s) legal readout' % (sgn, dirn)] += ok
            if ok:
                st['(%+d,%s) rect=Can(content)' % (sgn, dirn)] += (rectify(g, nest) == can_tab(tuple(content_of(g))))
for k in sorted(st): print("  %-28s %d" % (k, st[k]))
