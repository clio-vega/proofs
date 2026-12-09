"""Proposition C, verified.  Purbhoo Cor 3.2: migration is a BIJECTION between mosaics and
LR-tableaux with the same boundary.  Theorem A: the output mosaic M' depends only on gamma.
=> any flock produced by ANY legal order on M is the STANDARD-order output of a UNIQUE
mosaic M_sigma with the same boundary data.  So a non-standard order returns a correct
answer for the WRONG BOARD.  Test: for every divergent variant readout, find the sibling
mosaic whose Purbhoo migration produces it.
"""
import sys, copy, itertools
from collections import defaultdict
sys.path.insert(0, '/home/clio/projects/proofs/code-1207-Q602b')
from boards import all_boards
from eng import *
from flock import box_of, is_lr
from allorders import unique_flock
from verify import run_order, std_pres

MS = int(sys.argv[1]) if len(sys.argv) > 1 else 3
# index every board by boundary (lam,mu,nu) and record its PURBHOO readout
bank = defaultdict(list)
data = []
for bidx, (lam, mu, nu, M0) in enumerate(all_boards(MS, 4)):
    E, N = M0.nest[0]['u'], M0.nest[0]['w']
    flock = unique_flock(copy.deepcopy(M0), 0, E, N)
    if len(flock) > 5: continue
    bx = {t: box_of(M0, 0, M0.tiles[t][1], E, N) for t in flock}
    gA = {bx[t]: flock[t] for t in flock}
    stdo = tuple(reversed(sorted(flock, key=lambda t: (flock[t], bx[t][0]))))
    rs = []
    for perm in itertools.permutations(sorted(flock)):
        r = run_order(M0, perm, flock, bx, E, N)
        if r is None: continue
        r['ro'] = tuple(sorted(r['boxes'].items())); r['std'] = (perm == stdo)
        r['sop'] = std_pres(r['match'], gA, 0); r['perm'] = perm
        rs.append(r)
    pur = [r for r in rs if r['std']][0]
    bank[(lam, mu, nu)].append((bidx, pur['ro'], pur['TILING']))
    data.append((bidx, lam, mu, nu, gA, rs, pur))

print('boards with c = #mosaics per boundary > 1: %d of %d boundaries'
      % (sum(1 for v in bank.values() if len(v) > 1), len(bank)))
nfound = nmiss = 0
for bidx, lam, mu, nu, gA, rs, pur in data:
    variants = {r['ro'] for r in rs if r['lr']} - {pur['ro']}
    for v in variants:
        sibs = [b for b, ro, _ in bank[(lam, mu, nu)] if ro == v]
        hit = bool(sibs)
        nfound += hit; nmiss += (not hit)
        print('%s board#%d lam=%s mu=%s nu=%s: variant flock readout' %
              ('FOUND ' if hit else 'MISS  ', bidx, lam, mu, nu))
        print('        %s' % (v,))
        print('        is the PURBHOO readout of board(s) %s with the same boundary'
              % sibs if hit else '        matches NO board with this boundary')
        # and: do the two boards have the same final tiling? (Thm A says yes)
        if hit:
            t_self = pur['TILING']
            t_sib = [t for b, ro, t in bank[(lam, mu, nu)] if b == sibs[0]][0]
            print('        final tilings of board#%d and board#%d identical: %s'
                  % (bidx, sibs[0], t_self == t_sib))
print('\nvariant readouts explained as another board\'s Purbhoo readout: %d ; unexplained: %d'
      % (nfound, nmiss))
