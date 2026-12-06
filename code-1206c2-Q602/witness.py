"""Maximal-divergence witnesses per lesion  (choose-the-lesions-witness-instance-by-maximising-divergence),
   plus a 5th lesion on the SLIDE RULE itself: break the tie-break (slide the box to the RIGHT on ties)."""
import sys
from collections import Counter
from udkp import *
from census import partitions, sub_partitions, skew_ssyt
from report import udkp_noempty, allslides

def slide_tieright(T, b):
    """identical to slide() except: on a TIE, slide the box to the RIGHT.  Returns (tab,path,nties)"""
    e = dict(T.e); outer = list(T.outer); r, c = b; path = [(r, c)]; nt = 0
    while True:
        down  = e.get((r+1, c)) if (r+1 <= len(outer) and c <= part(tuple(outer), r+1)) else None
        right = e.get((r, c+1)) if (c+1 <= part(tuple(outer), r)) else None
        if down is None and right is None: break
        if down is not None and right is not None and down == right:
            nt += 1
            e[(r, c)] = e.pop((r, c+1)); c = c+1          # LESIONED: right, not below
        elif right is None or (down is not None and down < right):
            e[(r, c)] = e.pop((r+1, c)); r = r+1
        else:
            e[(r, c)] = e.pop((r, c+1)); c = c+1
        path.append((r, c))
    outer[r-1] -= 1
    inner = list(T.inner); inner[b[0]-1] -= 1
    return Tab(tuple(outer), tuple(inner), e), path, nt

def draw(T):
    out = []
    for r in range(1, len(T.outer)+1):
        row = []
        for c in range(1, T.outer[r-1]+1):
            v = T.val(r, c); row.append('.' if v == 0 else str(v))
        out.append(' '.join(row))
    return out

def main(maxnu, n):
    best = {}
    tie_tot = Counter()
    for A, B, b, path in allslides(maxnu, n):
        if not A.e: continue                 # skip the empty skew tableau
        d = len(A.outer) + 2; N = A.maxent() + 2
        sites = [(i, j) for i in range(1, d+1) for j in range(0, N+1)]
        for v in ['min', 'shift', 'swapbr', 'noempty']:
            bad = []
            for (i, j) in sites:
                ll, rr = (udkp_noempty(A, B, i, j) if v == 'noempty'
                          else udkp_at(A, B, i, j, variant=v))
                if ll != rr: bad.append((i, j, ll, rr))
            if bad and (v not in best or len(bad) > len(best[v][0])):
                best[v] = (bad, A, B, b, len(sites))
        # --- lesion 5: tie-break
        Bt, pt, nt = slide_tieright(A, b)
        if nt:
            tie_tot['slides_with_tie'] += 1
            bad = []
            for (i, j) in sites:
                ll, rr = udkp_at(A, Bt, i, j)
                if ll != rr: bad.append((i, j, ll, rr))
            tie_tot['ok' if not bad else 'fail'] += 1
            tie_tot['sites_bad'] += len(bad)
            if bad and ('tie' not in best or len(bad) > len(best['tie'][0])):
                best['tie'] = (bad, A, Bt, b, len(sites))
            if not bad: tie_tot['tie_void_instances'] += 1

    print('=== MAXIMAL-DIVERGENCE WITNESSES  (|nu| <= %d, entries 1..%d) ===' % (maxnu, n))
    for v in ['min', 'shift', 'swapbr', 'noempty', 'tie']:
        if v not in best: print('%-9s *** VOID: no witness ***' % v); continue
        bad, A, B, b, nsite = best[v]
        print('\n--- lesion %s : fails %d of %d sites on this instance ---' % (v, len(bad), nsite))
        print('    nu=%s  mu=%s  inside corner=%s' % (A.outer, A.inner, b))
        print('    A =', ' | '.join(draw(A)))
        print('    B =', ' | '.join(draw(B)))
        print('    failing sites (i,j,lhs,rhs):', bad[:10], '...' if len(bad) > 10 else '')
    print('\n=== tie-break lesion aggregate ===')
    print('   slides in which a tie actually occurs: %d' % tie_tot['slides_with_tie'])
    print('   of those, lesioned slide still satisfies udKP: %d ; violates it: %d'
          % (tie_tot['ok'], tie_tot['fail']))
    print('   total violated sites: %d' % tie_tot['sites_bad'])

if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]))
