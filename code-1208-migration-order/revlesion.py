"""LESION / VACUITY check on the payload clause (R) of reverse.py.

reverse.py measures that sigma^rev recovers M.  That number is worthless unless the
B->A direction is *order-dependent* too -- if EVERY legal B->A order of zeta' recovered M
then (R) would be void on the lattice and would certify nothing.  So, for each
FLOCK+SOP pair (M,sigma), enumerate ALL permutations of zeta', keep the legal ones, and
tabulate:

  * how many are legal, how many land in nest A, how many are FLOCK, how many SOP;
  * how many recover M;
  * how many DISTINCT output mosaics occur  <-- the dual of Theorem A.  If this is 1 the
    B->A output is order-independent and the whole route is vacuous; if >1 the route has
    content and (R) is a real constraint.

LESION L1: sigma^rev with one adjacent transposition.  Witness chosen by MAXIMISING
divergence (number of transpositions that change the output mosaic), searched not guessed.
"""
import sys, copy, itertools
from collections import Counter, defaultdict
sys.path.insert(0, '/home/clio/projects/proofs/code-1207-Q602b')
from boards import all_boards
from eng import *
from flock import box_of, induced, unit_dir, is_lr
from migrate import Board
from allorders import unique_flock, board_sig
from verify import std_pres
from reverse import fwd, rev, std_pres_key


def run(maxsize, rows=4, maxflock=6, only_nonstd=False):
    st = Counter(); best = []
    for bidx, (lam, mu, nu, M0) in enumerate(all_boards(maxsize, rows)):
        E, N = M0.nest[0]['u'], M0.nest[0]['w']
        flock = unique_flock(copy.deepcopy(M0), 0, E, N)
        if len(flock) > maxflock: continue
        bx = {t: box_of(M0, 0, M0.tiles[t][1], E, N) for t in flock}
        gA = {bx[t]: flock[t] for t in flock}
        stdorder = tuple(reversed(sorted(flock, key=lambda t: (flock[t], bx[t][0]))))
        sig0 = board_sig(M0)
        for perm in itertools.permutations(sorted(flock)):
            fw = fwd(M0, perm, flock, bx, E, N)
            if fw is None: continue
            if not (fw['lr'] and std_pres(fw['match'], gA, 0)): continue
            isstd = (perm == stdorder)
            if only_nonstd and isstd: continue
            tag = 'std' if isstd else 'nonstd'
            st['FLOCK+SOP pairs [%s]' % tag] += 1
            dv = tuple(-a for a in fw['E2'])              # WEST in the induced frame
            gB = fw['boxes']
            tiles = [(R, v) for R, v, t in fw['arr']]
            sigrev = [(R, v) for R, v, t in reversed(fw['arr'])]
            sigs = set(); nlegal = 0; nrec = 0; nfl = 0; nsop = 0
            for q in itertools.permutations(tiles):
                r, res = rev(fw, list(q), dv)
                if r is not None or res['dst'] != 0: continue
                nlegal += 1; sigs.add(res['sig'])
                nrec += (res['sig'] == sig0)
                nfl += res['lr']
                nsop += std_pres(res['match'], gB, 0)
            st['  legal B->A orders [%s]' % tag] += nlegal
            st['  of those, recover M [%s]' % tag] += nrec
            st['  of those, FLOCK [%s]' % tag] += nfl
            st['  of those, SOP [%s]' % tag] += nsop
            st['  pairs with a UNIQUE output mosaic over all legal B->A [%s]' % tag] += (
                len(sigs) == 1)
            st['  pairs with >1 output mosaic  (route has content) [%s]' % tag] += (
                len(sigs) > 1)
            # LESION L1: adjacent transpositions of sigma^rev
            ndiv = 0; nleg_l = 0
            for k in range(len(sigrev) - 1):
                q = list(sigrev); q[k], q[k+1] = q[k+1], q[k]
                r, res = rev(fw, q, dv)
                if r is not None or res['dst'] != 0: continue
                nleg_l += 1
                if res['sig'] != sig0: ndiv += 1
            st['  L1 legal adjacent transpositions of sigma^rev [%s]' % tag] += nleg_l
            st['  L1 of those that BREAK recovery (lesion fires) [%s]' % tag] += ndiv
            best.append((ndiv, nleg_l, len(sigs), nlegal, lam, mu, nu, bidx, isstd,
                         tuple(gA.items())))
    best.sort(reverse=True)
    return st, best


if __name__ == '__main__':
    ms = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    mf = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    on = len(sys.argv) > 3 and sys.argv[3] == 'nonstd'
    st, best = run(ms, 4, mf, on)
    print('### SCOPE maxsize=%d maxflock=%d only_nonstd=%s   reproduce: '
          'python3 revlesion.py %d %d %s' % (ms, mf, on, ms, mf, 'nonstd' if on else ''))
    for k in sorted(st): print('  %-62s %d' % (k, st[k]))
    print('\n--- L1 witnesses, max divergence first (ndiv, nlegal_transp, #outputs, '
          'nlegal_orders, lam, mu, nu, board#, isstd, gA) ---')
    for w in best[:8]: print('   %s' % (w,))
