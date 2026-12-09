"""THE LESION, chosen from Theorem A's dependency set rather than from the prose
neighbourhood (`derive-the-lesion-target-from-the-proofs-dependency-set`).

Theorem A's proof consumes exactly three things:
  (D1) Prop 3.1  -- all rhombi land in one nest, so nest C is untouched;
  (D2) nest A is EMPTY at the end  -- this is Lemma 2.6's hypothesis;
  (D3) Lemma 2.6 -- a mosaic with one empty nest is determined by its boundary data.

(D2) is the only one I can switch off by changing the experiment: migrate only the first
k < m rhombi of the flock.  Then nest A is NOT empty, Lemma 2.6 does not apply, and
Theorem A's conclusion should FAIL.

PRE-REGISTERED: if the partial mosaic is order-independent on every instance, the lesion
is VOID and Theorem A's hypothesis is not load-bearing for the measured phenomenon --
I must say so.  Score = fraction of (board, k) instances on which the partial mosaic
diverges, and I report the instance that MAXIMISES divergence
(`choose-the-lesions-witness-instance-by-maximising-divergence`).
"""
import sys, copy, itertools
from collections import Counter, defaultdict
sys.path.insert(0, '/home/clio/projects/proofs/code-1207-Q602b')
from boards import all_boards
from eng import *
from flock import box_of, induced, unit_dir, is_lr
from migrate import Board
from allorders import unique_flock


def partial(M0, order, flock, E, N, k, direction='N'):
    """send the first k rhombi of `order` only.  Returns the partial tiling + nests."""
    b = copy.deepcopy(M0)
    dvec = {'E': E, 'N': N, 'W': tuple(-a for a in E), 'S': tuple(-a for a in N)}[direction]
    d = unit_dir(dvec)
    inv = {t: ij for ij, t in b.nest[0]['pos'].items()}
    dst = None
    for t in order[:k]:
        cell = inv[t]
        if not Board.is_ideal(set(b.nest[0]['pos']) - {cell}): return None
        del b.nest[0]['pos'][cell]
        try: R, X, ij, st = b.journey(t, 0, d)
        except RuntimeError: return None
        if dst is not None and dst != X: return None
        dst = X
    return dict(TILING=tuple(sorted((kd, tuple(sorted(vs))) for kd, vs in b.tiles.values())),
                NESTA=tuple(sorted(b.nest[0]['pos'])),
                NESTB=tuple(sorted(b.nest[1]['pos'])),
                NESTC=tuple(sorted(b.nest[2]['pos'])))


def run(maxsize, rows=4, maxflock=5):
    st = Counter(); best = None
    for bidx, (lam, mu, nu, M0) in enumerate(all_boards(maxsize, rows)):
        E, N = M0.nest[0]['u'], M0.nest[0]['w']
        flock = unique_flock(copy.deepcopy(M0), 0, E, N)
        m = len(flock)
        if m > maxflock or m < 2: continue
        # legal full orders only, so every prefix is a legal partial migration
        legal = []
        for perm in itertools.permutations(sorted(flock)):
            b = copy.deepcopy(M0); inv = {t: ij for ij, t in b.nest[0]['pos'].items()}
            ok = True; cur = set(b.nest[0]['pos'])
            for t in perm:
                if not Board.is_ideal(cur - {inv[t]}): ok = False; break
                cur.discard(inv[t])
            if ok: legal.append(perm)
        # Group prefixes of length k by the SET of rhombi sent.  Comparing across
        # different sets is vacuous -- nest A then differs for a trivial reason
        # (`a-lesion-can-be-void-on-the-lattice`, in a new guise).  Only the ORDER
        # inside one set is the lesioned variable.
        for k in range(1, m + 1):
            byset = defaultdict(list)
            for p in legal: byset[frozenset(p[:k])].append(p)
            for S, ps in byset.items():
                if len(ps) < 2 and k < m: continue
                res = [partial(M0, p, flock, E, N, k) for p in ps]
                res = [r for r in res if r is not None]
                if not res: continue
                nt = len({r['TILING'] for r in res})
                st['k=%d: order-classes compared' % k] += 1
                st['k=%d: distinct prefix orders in the class' % k] += len(res)
                st['instances (board,k,set)'] += 1
                st['k=%d: mosaic UNIQUE' % k] += (nt == 1)
                if k < m:
                    st['PARTIAL (k<m, nest A NONempty): mosaic unique'] += (nt == 1)
                    st['PARTIAL (k<m, nest A NONempty): mosaic DIVERGES'] += (nt > 1)
                else:
                    st['FULL (k=m, nest A empty): mosaic unique'] += (nt == 1)
                    st['FULL (k=m, nest A empty): mosaic DIVERGES'] += (nt > 1)
                assert len({r['NESTA'] for r in res}) == 1, 'nest A must agree within a set-class'
                if k < m and (best is None or (nt, len(res)) > (best[0], best[7])):
                    best = (nt, lam, mu, nu, bidx, k, m, len(res),
                            len({r['NESTA'] for r in res}), len({r['NESTB'] for r in res}),
                            len({r['NESTC'] for r in res}))
    return st, best


if __name__ == '__main__':
    ms = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    st, best = run(ms, 4, int(sys.argv[2]) if len(sys.argv) > 2 else 5)
    for k in sorted(st): print('  %-42s %d' % (k, st[k]))
    if best:
        print('\nMAX-DIVERGENCE instance for the lesion:')
        print('  lam=%s mu=%s nu=%s  board#%d  k=%d of m=%d  legal prefixes=%d'
              % (best[1], best[2], best[3], best[4], best[5], best[6], best[7]))
        print('  distinct partial MOSAICS = %d ; distinct nest A = %d, nest B = %d, nest C = %d'
              % (best[0], best[8], best[9], best[10]))
