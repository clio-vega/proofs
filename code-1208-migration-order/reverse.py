"""STEP 0 of PROVE 2026-12-08 c2 -- the REVERSAL PREMISE (P).

(P)  For every mosaic M (|alpha|,|beta| <= maxsize) and every legal order sigma of its
     nest-A flock that is FLOCK and SOP: read the reverse word sigma^rev as a sequence of
     B->A sends starting from (M.sigma, f'_sigma).  Is it
       (1) LEGAL   -- each sent rhombus an outer corner of the current nest-B ideal,
                      every journey succeeds, and all land in the SAME nest (Prop 3.1),
                      and that nest is A;
       (2) FLOCK   -- the B->A output is an LR tableau (Thm 1 clause 1);
       (3) SOP     -- the induced matching preserves the standard order OF f'_sigma
                      (Thm 1 clause 2).
     Reported separately, with a denominator and a scope line.

FRAME.  Purbhoo l.613-617, verbatim: "because orientations can become rotated during
migration, migration south is not necessarily the inverse of migration north.  If the
orientation is not rotated (i.e. E = E'), then north and south migration are mutually
inverse, as are east and west migration.  Otherwise, north and west migration are
mutually inverse, as are east and south migration.  IN SINGLE MOSAICS, ONLY THE LATTER
CASE OCCURS."  The forward run here is migration NORTH in nest A's frame (E,N)=(u,w)
(allorders.migrate_in_order's default), so the reverse is migration WEST in the INDUCED
frame (E',N'): direction vector -E'.  All four candidates are tried and reported, and
sigma_std^rev is the calibration: Theorem 2 says it must pass.
"""
import sys, copy, itertools, math
from collections import Counter, defaultdict
sys.path.insert(0, '/home/clio/projects/proofs/code-1207-Q602b')
from boards import all_boards
from eng import *
from flock import box_of, induced, unit_dir, is_lr
from migrate import Board
from allorders import unique_flock, board_sig
from verify import std_pres


def fwd(M0, order, flock, bx, E, N):
    """A->B migration in `order` (direction NORTH in nest A's frame).  None if illegal."""
    b = copy.deepcopy(M0)
    d = unit_dir(N)
    inv = {t: ij for ij, t in b.nest[0]['pos'].items()}
    arr = []                                     # (newtid, value, original tid) in SEND order
    dst = None
    for t in order:
        cell = inv[t]
        if not Board.is_ideal(set(b.nest[0]['pos']) - {cell}): return None
        del b.nest[0]['pos'][cell]
        try: R, X, ij, st = b.journey(t, 0, d)
        except RuntimeError: return None
        if dst is not None and dst != X: return None
        dst = X; arr.append((R, flock[t], t))
    E2, N2, ang = induced(b, dst, E, N)
    sbox = {R: box_of(b, dst, b.tiles[R][1], E2, N2) for R, v, t in arr}
    boxes = {sbox[R]: v for R, v, t in arr}
    match = {bx[t]: sbox[R] for R, v, t in arr}
    return dict(b=b, dst=dst, E2=E2, N2=N2, ang=ang, arr=arr, sbox=sbox,
                boxes=boxes, match=match, lr=is_lr(boxes))


def rev(fw, seq, dvec):
    """B->A migration of the arrived rhombi in `seq` (list of (tid,value)) in direction
    `dvec`.  Returns (reason|None, result dict)."""
    b = copy.deepcopy(fw['b']); src = fw['dst']
    d = unit_dir(dvec)
    inv = {t: ij for ij, t in b.nest[src]['pos'].items()}
    out = []; dst = None
    for R, v in seq:
        cell = inv[R]
        if not Board.is_ideal(set(b.nest[src]['pos']) - {cell}):
            return 'illegal: %s not an outer corner of nest B' % (cell,), None
        del b.nest[src]['pos'][cell]
        try: R2, X, ij, st = b.journey(R, src, d)
        except RuntimeError as e:
            return 'journey failed: %s' % e, None
        if dst is not None and dst != X:
            return 'Prop 3.1 violated (two destinations)', None
        dst = X; out.append((R2, v, R))
    E3, N3, ang = induced(b, dst, fw['E2'], fw['N2'])
    dbox = {R: box_of(b, dst, b.tiles[R2][1], E3, N3) for R2, v, R in out}
    boxes = {dbox[R]: v for R2, v, R in out}
    match = {fw['sbox'][R]: dbox[R] for R2, v, R in out}
    return None, dict(b=b, dst=dst, boxes=boxes, match=match, lr=is_lr(boxes),
                      E3=E3, N3=N3, ang=ang, sig=board_sig(b))


def std_pres_key(match, key, wcoord=0):
    """std_pres, but the source cells are ordered by an explicit key (value, tie-break)."""
    byval = defaultdict(list)
    for c, k in key.items(): byval[k[0]].append(c)
    for v, cs in byval.items():
        cs = sorted(cs, key=lambda c: key[c][1])
        img = [match[c] for c in cs]
        if any(img[i][wcoord] > img[i+1][wcoord] for i in range(len(img)-1)): return False
    return True


DIRS = ['-E2 (WEST, induced frame)', '-N2 (SOUTH, induced frame)',
        '-E  (WEST, nest-A frame)',  '-N  (SOUTH, nest-A frame)']
def dirvecs(E, N, E2, N2):
    neg = lambda v: tuple(-a for a in v)
    return [neg(E2), neg(N2), neg(E), neg(N)]


def run(maxsize, rows=4, maxflock=6, dirpick=0, verbose=0):
    st = Counter(); witness = defaultdict(list); calib = Counter()
    for bidx, (lam, mu, nu, M0) in enumerate(all_boards(maxsize, rows)):
        E, N = M0.nest[0]['u'], M0.nest[0]['w']
        flock = unique_flock(copy.deepcopy(M0), 0, E, N)
        if len(flock) > maxflock: continue
        bx = {t: box_of(M0, 0, M0.tiles[t][1], E, N) for t in flock}
        gA = {bx[t]: flock[t] for t in flock}
        stdorder = tuple(reversed(sorted(flock, key=lambda t: (flock[t], bx[t][0]))))
        sig0 = board_sig(M0)
        st['boards'] += 1
        for perm in itertools.permutations(sorted(flock)):
            fw = fwd(M0, perm, flock, bx, E, N)
            if fw is None: continue
            st['legal (A->B)'] += 1
            sop = std_pres(fw['match'], gA, 0)
            if not (fw['lr'] and sop): continue
            isstd = (perm == stdorder)
            st['FLOCK and SOP'] += 1
            st['  of which NON-STANDARD  <-- VACUITY GATE'] += (not isstd)
            st['  of which standard'] += isstd

            # ---- the reversal
            seq = [(R, v) for R, v, t in reversed(fw['arr'])]
            dvs = dirvecs(E, N, fw['E2'], fw['N2'])
            # calibration: on the STANDARD order, which direction works at all?
            if isstd:
                for k, dv in enumerate(dvs):
                    r, res = rev(fw, seq, dv)
                    calib['dir %-28s legal' % DIRS[k]] += (r is None)
                    if r is None:
                        calib['dir %-28s dst==A' % DIRS[k]] += (res['dst'] == 0)
                        calib['dir %-28s recovers M' % DIRS[k]] += (res['sig'] == sig0)
            dv = dvs[dirpick]
            reason, res = rev(fw, seq, dv)
            tag = 'std' if isstd else 'nonstd'
            if reason is not None:
                st['(1) LEGAL  FAIL [%s]' % tag] += 1
                st['     reason: ' + reason.split(':')[0]] += 1
                witness['legalfail'].append((lam, mu, nu, bidx, perm, isstd, reason))
                continue
            if res['dst'] != 0:
                st['(1) LEGAL  FAIL [%s] (landed in nest %d, not A)' % (tag, res['dst'])] += 1
                witness['wrongnest'].append((lam, mu, nu, bidx, perm, isstd, res['dst']))
                continue
            st['(1) LEGAL  pass [%s]' % tag] += 1
            st['(2) FLOCK  %s [%s]' % ('pass' if res['lr'] else 'FAIL', tag)] += 1
            # (3) SOP relative to f'_sigma  (the readout being reversed)  -- both coords
            gB = fw['boxes']
            s3a0 = std_pres(res['match'], gB, 0); s3a1 = std_pres(res['match'], gB, 1)
            # (3') the OTHER labelling.  f'_sigma(m(d)) = f(d) by definition, so ordering
            # zeta' by *value* is the same either way; the only thing that can differ is the
            # west-to-east tie-break.  (3) breaks ties by the B-frame column of d'; (3')
            # breaks them by the A-frame column of its preimage d.  Those are different
            # orders exactly when m_sigma is not column-monotone.
            invm = {v: k for k, v in fw['match'].items()}
            keyA = {b_: (gB[b_], invm[b_][0]) for b_ in gB}
            s3b0 = std_pres_key(res['match'], keyA, 0)
            st['(3) and (3\') differ as orders on zeta\' [%s]' % tag] += (
                sorted(gB, key=lambda c: (gB[c], c[0])) != sorted(gB, key=lambda c: keyA[c]))
            st['(3) SOP wrt f_sigma coord0 %s [%s]' % ('pass' if s3a0 else 'FAIL', tag)] += 1
            st['(3) SOP wrt f_sigma coord1 %s [%s]' % ('pass' if s3a1 else 'FAIL', tag)] += 1
            st["(3') SOP wrt f       coord0 %s [%s]" % ('pass' if s3b0 else 'FAIL', tag)] += 1
            # ---- the payload: does the reversal recover M?
            rec = (res['sig'] == sig0)
            st['(R) recovers M [%s]' % tag] += rec
            st['(R) does NOT recover M [%s]' % tag] += (not rec)
            if not rec: witness['norecover'].append((lam, mu, nu, bidx, perm, isstd))
            if not res['lr']: witness['flockfail'].append((lam, mu, nu, bidx, perm, isstd))
            if not s3a0: witness['sopfail'].append((lam, mu, nu, bidx, perm, isstd,
                                                    gB, res['boxes'], res['match']))
            # ---- EXTRA (beyond (P)): run the PRESCRIBED west order on (M',f'_sigma).
            # By Prop C + Thm 2 its output is M_sigma.  So "== M" IS Conjecture D, measured
            # through the output mosaic instead of through the readout.
            pres_boxes = sorted(gB, key=lambda c: (gB[c], c[0]))   # west = minimal first
            b2t = {fw['sbox'][R]: (R, v) for R, v, t in fw['arr']}
            pseq = [b2t[c] for c in pres_boxes]
            pr, pres = rev(fw, pseq, dv)
            if pr is not None:
                st['[X] prescribed west order ILLEGAL [%s]' % tag] += 1
            else:
                st['[X] prescribed west: output == M [%s]' % tag] += (pres['sig'] == sig0)
                st['[X] prescribed west: output != M  (= M_sigma != M) [%s]' % tag] += (
                    pres['sig'] != sig0)
                st['[X] prescribed west == sigma^rev output [%s]' % tag] += (
                    pres['sig'] == res['sig'])
            # is sigma^rev literally Purbhoo's prescribed WEST order for f'_sigma?
            # west = minimal first = INCREASING in the standard order of f'_sigma
            prescribed = tuple(sorted(gB, key=lambda c: (gB[c], c[0])))
            actual = tuple(fw['sbox'][R] for R, v in seq)
            st['sigma^rev IS the prescribed west order [%s]' % tag] += (actual == prescribed)
    return st, calib, witness


if __name__ == '__main__':
    ms = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    mf = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    dp = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    st, calib, wit = run(ms, 4, mf, dp)
    print('### SCOPE: maxsize=%d (|lam|,|mu| <= %d), rows<=4, maxflock=%d, '
          'reverse direction = %s' % (ms, ms, mf, DIRS[dp]))
    print('### reproduce: python3 reverse.py %d %d %d' % (ms, mf, dp))
    print('\n--- VACUITY GATE (printed before any score) ---')
    for k in sorted(st):
        if 'VACUITY' in k or k.startswith('boards') or k.startswith('legal') or k == 'FLOCK and SOP' or 'standard' in k:
            print('  %-58s %d' % (k, st[k]))
    print('\n--- CALIBRATION: sigma_std^rev, all four directions (Thm 2 says it must work) ---')
    for k in sorted(calib): print('  %-58s %d' % (k, calib[k]))
    print('\n--- (P): the three clauses, separately ---')
    for k in sorted(st): print('  %-58s %d' % (k, st[k]))
    print('\n--- witnesses ---')
    for key in wit:
        print('  %s: %d' % (key, len(wit[key])))
        for w in wit[key][:3]: print('     %s' % (w[:6],))
