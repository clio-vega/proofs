"""THE CANDIDATE THEOREM: the readout is invariant over every legal sending order whose
matching  d -> d'  preserves Purbhoo's standard order (Thm 1, l.604).

Classes of legal order, nested:
   LEGAL  >  FLOCK (output is an LR-tableau)  >  SOP (matching preserves standard order)
Purbhoo's own order is in all three (measured).  Question: is the readout constant on SOP?
"""
import sys, copy, itertools
from collections import Counter, defaultdict
sys.path.insert(0, '/home/clio/projects/proofs/code-1207-Q602b')
from boards import all_boards
from eng import *
from flock import box_of, induced, unit_dir, is_lr
from migrate import Board
from allorders import unique_flock
from verify import run_order, std_pres


def run(maxsize, rows=4, maxflock=6):
    st = Counter(); bad = []
    for bidx, (lam, mu, nu, M0) in enumerate(all_boards(maxsize, rows)):
        E, N = M0.nest[0]['u'], M0.nest[0]['w']
        flock = unique_flock(copy.deepcopy(M0), 0, E, N)
        if len(flock) > maxflock: continue
        bx = {t: box_of(M0, 0, M0.tiles[t][1], E, N) for t in flock}
        gA = {bx[t]: flock[t] for t in flock}
        stdorder = tuple(reversed(sorted(flock, key=lambda t: (flock[t], bx[t][0]))))
        rows_ = []
        for perm in itertools.permutations(sorted(flock)):
            r = run_order(M0, perm, flock, bx, E, N)
            if r is None: continue
            r['sop'] = std_pres(r['match'], gA, 0)
            r['std'] = (perm == stdorder)
            r['ro'] = tuple(sorted(r['boxes'].items()))
            rows_.append(r)
        if not rows_: continue
        st['boards'] += 1
        st['legal'] += len(rows_)
        FL = [r for r in rows_ if r['lr']]
        SOP = [r for r in rows_ if r['sop']]
        FSOP = [r for r in rows_ if r['sop'] and r['lr']]
        st['flock'] += len(FL); st['sop'] += len(SOP); st['flock&sop'] += len(FSOP)
        st['sop => flock'] += sum(1 for r in SOP if r['lr'])
        st['flock => sop'] += sum(1 for r in FL if r['sop'])
        st['readout unique on LEGAL'] += (len({r['ro'] for r in rows_}) == 1)
        st['readout unique on FLOCK'] += (len({r['ro'] for r in FL}) == 1) if FL else 0
        st['readout unique on SOP'] += (len({r['ro'] for r in SOP}) == 1) if SOP else 0
        st['readout unique on FLOCK&SOP'] += (len({r['ro'] for r in FSOP}) == 1) if FSOP else 0
        st['Purbhoo order in SOP'] += any(r['std'] and r['sop'] for r in rows_)
        if SOP and len({r['ro'] for r in SOP}) != 1:
            bad.append(('SOP', lam, mu, nu, bidx, sorted({r['ro'] for r in SOP}), gA))
        if FSOP and len({r['ro'] for r in FSOP}) != 1:
            bad.append(('FLOCK&SOP', lam, mu, nu, bidx, sorted({r['ro'] for r in FSOP}), gA))
        # is the Purbhoo readout the common value when SOP is a singleton class?
        pur = [r['ro'] for r in rows_ if r['std']][0]
        st['SOP readouts all equal Purbhoo'] += all(r['ro'] == pur for r in SOP)
        st['FLOCK readouts all equal Purbhoo'] += all(r['ro'] == pur for r in FL)
    return st, bad


if __name__ == '__main__':
    ms = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    mf = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    st, bad = run(ms, 4, mf)
    print('### maxsize=%d maxflock=%d' % (ms, mf))
    for k in sorted(st): print('  %-44s %d' % (k, st[k]))
    print('\n### counterexamples: %d' % len(bad))
    for x in bad:
        print('  %s lam=%s mu=%s nu=%s board#%d gA=%s' % (x[0], x[1], x[2], x[3], x[4], x[6]))
        for ro in x[5]: print('      %s' % (ro,))
