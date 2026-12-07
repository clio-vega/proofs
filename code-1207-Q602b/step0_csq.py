"""STEP 0 (PROVE 2026-12-07 c1).  Test C^2 = id, i.e. the HK coboundary relation
   sigma_{B(mu),B(lam)} o sigma_{B(lam),B(mu)} = id_{B(lam) (x) B(mu)}.

C is the Henriques-Kamnitzer crystal commutor
   sigma(b (x) c) = xi( xi(c) (x) xi(b) ),
xi = Lusztig/Schuetzenberger involution on each connected component
(HK math/0408114 gfin.tex l.1088-1094; coboundary axiom there too).

NOTE ON TYPES.  C is NOT an endomorphism: C_{lam,mu}: B(lam)(x)B(mu) -> B(mu)(x)B(lam).
"C^2 = id" therefore means C_{mu,lam} o C_{lam,mu} = id.  Reported separately on
  (a) highest-weight elements b (x) u_mu of weight nu   <- the slot used by the Corollary
  (b) ALL elements of B(lam) (x) B(mu)                  <- the full coboundary axiom
"""
import sys, itertools
from collections import Counter
sys.path.insert(0, '/home/clio/projects/proofs/code-1205c2-Q585-H2')
import fresh as H

def C(b, c, lam, mu, n):
    """returns (c', b') with C(b (x) c) = c' (x) b'; c' in SSYT(mu), b' in SSYT(lam)."""
    cp, bp = H.hk(b, c, lam, mu, n, variant='hk')
    return cp, bp

def shape(T):
    R = H.rows_of(T); return tuple(len(R[r]) for r in sorted(R))

def run_hw(maxn, n, label):
    tot = ok = okshape = 0
    bad = []
    for sn in range(0, maxn+1):
        for nu in H.partitions(sn, n):
            for sl in range(1, sn+1):
                for lam in H.partitions(sl, n):
                    for mu in H.partitions(sn-sl, n):
                        if not mu: continue
                        um = H.can(mu)
                        for b in H.ssyt_skew(lam, (), n):
                            w = H.read(b) + H.read(um)
                            if not H.is_lattice_suffixes(w): continue
                            if H.content({**{(99,i):v for i,v in enumerate(w)}}, n) != H.pad(nu, n): continue
                            tot += 1
                            cp, bp = C(b, um, lam, mu, n)
                            okshape += (shape(cp) == H.trim(mu) and shape(bp) == H.trim(lam))
                            b2, c2 = C(cp, bp, mu, lam, n)   # C_{mu,lam}
                            if b2 == b and c2 == um: ok += 1
                            else: bad.append((lam, mu, nu, b))
    print("%-36s C_{mu,lam} o C_{lam,mu} == id on hw:  %d/%d   (shape check %d/%d)"
          % (label, ok, tot, okshape, tot))
    if bad: print("   FAILURES:", bad[:5], "total", len(bad))
    return tot, ok

def run_all(maxsz, n, label):
    """ALL elements of B(lam)(x)B(mu), |lam|+|mu| <= maxsz."""
    tot = ok = 0; bad = []
    for sl in range(1, maxsz+1):
        for lam in H.partitions(sl, n):
            for sm in range(1, maxsz-sl+1):
                for mu in H.partitions(sm, n):
                    for b in H.ssyt_skew(lam, (), n):
                        for c in H.ssyt_skew(mu, (), n):
                            tot += 1
                            cp, bp = C(b, c, lam, mu, n)
                            b2, c2 = C(cp, bp, mu, lam, n)
                            if (b2, c2) == (b, c): ok += 1
                            else: bad.append((lam, mu, b, c))
    print("%-36s C_{mu,lam} o C_{lam,mu} == id on ALL: %d/%d" % (label, ok, tot))
    if bad: print("   FAILURES:", bad[:5], "total", len(bad))
    return tot, ok

if __name__ == "__main__":
    run_hw(7, 4, "|nu|<=7, n=4, lam,mu nonempty")
    run_hw(8, 4, "|nu|=8 included, n=4")
    run_hw(6, 6, "|nu|<=6, n=6")
    run_all(5, 4, "|lam|+|mu|<=5, n=4")
