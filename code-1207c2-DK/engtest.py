"""Q602-DK-octahedron-external-test, PROVE 2026-12-07 c2.

Embed the engine's migration-sweep F-array into Danilov-Koshevoy's pyramid by
    L'(t,i,j) = (2j-i, 2t+i, i)        [one of the 16 maps carrying udKP to DK (trop)]
so that DK level k = my row index i, DK base {k=0} = {i=0} (where Iwao's F vanishes
identically), DK alpha-faces = {t=0} u {j=i}, DK beta-faces = {j=n} u {t+i=n}.
Pyramid: {(t,i,j): 0<=i<=n, i<=j<=n, 0<=t<=n-i}.

    g(a,b) = F^0_{b,a}            (b<=a)      g(a,b) = F^{b-a}_{a,a}        (b>=a)
    h(a,b) = F^{n-b}_{a,n}        (b>=a)      h(a,b) = F^{n-b}_{b,n-a+b}    (b<=a)

Then test DK Theorem 3 (tropicFZ.tex l.780): g supermodular => h inframodular.
"""
import sys, copy
sys.path.insert(0, '/home/clio/projects/proofs/code-1207-Q602b')
sys.path.insert(0, '/home/clio/projects/proofs/code-1207c2-DK')
from collections import Counter
from boards import all_boards
from traced import A_flock_migration
from eng import *
from udkp import *
import dk

def sweep_F(M0):
    """the P52 readout sequence of one migration sweep -> list of F^t matrices (as dicts)."""
    fl, dst, tr = A_flock_migration(M0)
    boards = [M0] + [e['board'] for e in tr]
    cells = [e['src_cell'] for e in tr]
    nest = set(M0.nest[0]['pos']); seq = []
    for k, Mk in enumerate(boards):
        seq.append((set(nest), g_of(Mk)))
        if k < len(cells): nest.discard(cells[k])
    imax = max(max(r for r, c in ftab(n, g)) for n, g in seq) + 2
    jmax = max(max(ftab(n, g).values()) for n, g in seq) + 2
    return [Fmat(ftab(n, g), imax+1, jmax+1) for n, g in seq], imax, jmax

def F_at(Fs, t, i, j):
    """F^t_{i,j}, saturating in i and j (both are cumulative counts, so constant past the end)."""
    t = min(t, len(Fs)-1)
    row = Fs[t]
    i = min(i, len(row)-1); j = min(j, len(row[0])-1)
    return float(row[i][j])

def g_of_sweep(Fs, n, lesion=None):
    g = {}
    for a in range(n+1):
        for b in range(n+1):
            if lesion == 'transpose':  a_, b_ = b, a
            else:                      a_, b_ = a, b
            g[(a, b)] = F_at(Fs, 0, b_, a_) if b_ <= a_ else F_at(Fs, b_-a_, a_, a_)
    return g

def h_of_sweep(Fs, n, lesion=None):
    h = {}
    for a in range(n+1):
        for b in range(n+1):
            if lesion == 'timeflip':   bb = b          # LESION: drop the n-b time reversal
            else:                      bb = n-b
            h[(a, b)] = F_at(Fs, bb, a, n) if b >= a else F_at(Fs, bb, b, n-a+b)
    return h

def grade(lam, mu, nu, M0, nmax=None):
    Fs, imax, jmax = sweep_F(M0)
    T = len(Fs)-1
    n = min(T, imax, jmax) if nmax is None else nmax
    if n < 2: return None
    out = dict(lam=lam, mu=mu, nu=nu, n=n, T=T)
    g = g_of_sweep(Fs, n); h = h_of_sweep(Fs, n)
    sm = [v for _, v in dk.supermod_sites(g, n)]
    out['sm_ok'], out['sm_n'] = sum(1 for v in sm if v >= -1e-9), len(sm)
    im = [v for _, v in dk.inframod_sites(h, n)]
    out['im_ok'], out['im_n'] = sum(1 for v in im if v >= -1e-9), len(im)
    out['bdry'] = all(abs(h[(a, 0)]) < 1e-9 and abs(h[(0, a)]) < 1e-9 for a in range(n+1))
    out['corner'] = h[(n-1, n-1)] <= h[(n, n)] + 1e-9
    out['apex'] = abs(g[(n, n)]-h[(n, n)]) < 1e-9
    # does DK's own propagation from MY g reproduce MY h?
    f = dk.propagate(g, n); hp = dk.read_h(f, n)
    out['prop_ok'] = sum(1 for k in h if k in hp and abs(h[k]-hp[k]) < 1e-9)
    out['prop_n'] = len(h)
    return out

if __name__ == '__main__':
    N = int(sys.argv[1]); rows = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    st = Counter(); bad = []
    for lam, mu, nu, M0 in all_boards(N, rows):
        r = grade(lam, mu, nu, M0)
        if r is None: st['skipped n<2'] += 1; continue
        st['pyramids'] += 1
        for k in ('sm_ok','sm_n','im_ok','im_n','prop_ok','prop_n'): st[k] += r[k]
        st['bdry h(*,0)=h(0,*)=0'] += r['bdry']
        st['corner h(n-1,n-1)<=h(n,n)'] += r['corner']
        st['apex g(n,n)=h(n,n)'] += r['apex']
        st['g supermodular (all sites)'] += (r['sm_ok'] == r['sm_n'])
        st['h inframodular (all sites)'] += (r['im_ok'] == r['im_n'])
        st['DK propagation reproduces h'] += (r['prop_ok'] == r['prop_n'])
        if r['im_ok'] != r['im_n'] and len(bad) < 6: bad.append(r)
        st['n=%d' % r['n']] += 1
    print("=== DK Theorem 3 vs the engine:  |lam|,|mu| <= %d, <=%d rows" % (N, rows))
    for k in sorted(st): print("  %-34s %d" % (k, st[k]))
    for b in bad: print("INFRAMOD FAIL", b)
