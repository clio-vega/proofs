"""Q602b LITERAL: the intermediate readouts of ONE Purbhoo migration sweep
(nest A's unique flock migrated into nest B, in migrate_flock's own `order`).

Two candidate readouts at migration time t:
  (P52) the Purbhoo Prop-5.2 readout g(M^{(t)}) on theta^{(t)}/nu^{(t)}  -- the object
        H1-naive-local-lemma's `reason` field prescribed;
  (NAIVE) the partial landing tableau of the MIGRATING flock itself: labels at the t cells
        landed in nest B, with nest B's original ideal as the 0-filled inner shape.
Diagnostics: legality (semistandard + straight outer), W>=0, Q in {0,1}, eq:udKP, lesions."""
import sys, copy
from collections import Counter
from boards import all_boards
from traced import A_flock_migration
from eng import *
from udkp import *

def legal_0filled(inner, g):
    """is (inner, g) a 0-filled skew tableau in the sense of def:tab?"""
    if set(inner) & set(g): return False
    th = set(inner) | set(g)
    if not Board.is_ideal(th): return False
    if not Board.is_ideal(set(inner)): return False
    return semistd(g)

def run(maxsize, rows=4):
    st = Counter(); fails = []
    for lam, mu, nu, M0 in all_boards(maxsize, rows):
        nest0 = set(M0.nest[0]['pos'])
        B0 = set(M0.nest[1]['pos'])
        fl, dst, tr = A_flock_migration(M0)
        st['migrations'] += 1
        # ---------- (P52) ----------
        boards = [M0] + [e['board'] for e in tr]
        cells  = [e['src_cell'] for e in tr]
        seq = []
        nest = set(nest0)
        for k, Mk in enumerate(boards):
            g = g_of(Mk)
            st['P52 states'] += 1
            st['P52 legal 0-filled'] += legal_0filled(nest, g)
            seq.append((set(nest), g))
            if k < len(cells): nest.discard(cells[k])
        # per-step slide check
        for k in range(len(cells)):
            (n1, g1), (n2, g2) = seq[k], seq[k+1]
            pred, e = fslide(g1, cells[k])
            st['P52 steps'] += 1
            st['P52 step is one inward slide'] += (pred == g2)
        # udKP + diagnostics along the whole sweep
        imax = max(max(r for r, c in ftab(n, g)) for n, g in seq) + 2
        jmax = max(max(ftab(n, g).values()) for n, g in seq) + 2
        Fs = [Fmat(ftab(n, g), imax+1, jmax+1) for n, g in seq]
        for t in range(len(Fs)-1):
            for i, j, l, r in udkp_sites(Fs[t], Fs[t+1], imax, jmax):
                st['P52 udKP sites'] += 1
                if l == r: st['P52 udKP ok'] += 1
                elif len(fails) < 3: fails.append(('P52 udKP', lam, mu, nu, t, i, j, l, r))
            for i, j, l, r in udkp_sites_shift(Fs[t], Fs[t+1], imax, jmax):
                st['L-shift sites'] += 1; st['L-shift ok'] += (l == r)
            Fn1 = Fmat_noempty(ftab(*seq[t]), imax+1, jmax+1)
            Fn2 = Fmat_noempty(ftab(*seq[t+1]), imax+1, jmax+1)
            for i, j, l, r in udkp_sites(Fn1, Fn2, imax, jmax):
                st['L-noempty sites'] += 1; st['L-noempty ok'] += (l == r)
            # LESION 'reverse': pair t with the time-reversed partner (H1-naive-local-lemma's
            # reverse-order observation), i.e. compare S^t with S^{T-1-t}
            u = len(Fs)-1-t
            if u != t+1:
                for i, j, l, r in udkp_sites(Fs[t], Fs[u], imax, jmax):
                    st['L-reverse sites'] += 1; st['L-reverse ok'] += (l == r)
        for n, g in seq:
            W = Wmat(ftab(n, g), imax, jmax)
            st['P52 W sites'] += len(W); st['P52 W>=0'] += sum(1 for v in W.values() if v >= 0)
        for t in range(len(seq)-1):
            Q = Qmat(ftab(*seq[t]), ftab(*seq[t+1]), imax, jmax)
            st['P52 Q sites'] += len(Q); st['P52 Q in {0,1}'] += sum(1 for v in Q.values() if v in (0,1))
        # ---------- (NAIVE) ----------
        nseq = []
        for k in range(len(tr)+1):
            land = {tr[i]['land']: tr[i]['value'] for i in range(k)}
            nseq.append((set(B0), land))
            st['NAIVE states'] += 1
            st['NAIVE legal 0-filled'] += legal_0filled(set(B0), land)
        ni = max(max([r for r, c in ftab(n, g)] or [0]) for n, g in nseq) + 2
        nj = max(max(list(ftab(n, g).values()) or [0]) for n, g in nseq) + 2
        NF = [Fmat(ftab(n, g), ni+1, nj+1) for n, g in nseq]
        for t in range(len(NF)-1):
            for i, j, l, r in udkp_sites(NF[t], NF[t+1], ni, nj):
                st['NAIVE udKP sites'] += 1; st['NAIVE udKP ok'] += (l == r)
        for n, g in nseq:
            W = Wmat(ftab(n, g), ni, nj)
            st['NAIVE W sites'] += len(W); st['NAIVE W>=0'] += sum(1 for v in W.values() if v >= 0)
        for t in range(len(nseq)-1):
            Q = Qmat(ftab(*nseq[t]), ftab(*nseq[t+1]), ni, nj)
            st['NAIVE Q sites'] += len(Q); st['NAIVE Q in {0,1}'] += sum(1 for v in Q.values() if v in (0,1))
    return st, fails

if __name__ == '__main__':
    N = int(sys.argv[1]); rows = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    st, fails = run(N, rows)
    print("=== Purbhoo migration sweep (A-flock -> B), |lam|,|mu| <= %d, <=%d rows" % (N, rows))
    for k in sorted(st): print("  %-40s %d" % (k, st[k]))
    for f in fails: print("FAIL", f)
