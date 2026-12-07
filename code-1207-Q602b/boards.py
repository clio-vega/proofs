"""Board census for PROVE 2026-12-07 c1.  Unlike code-1202c2/j1.py (which filtered
len(lam)==2 and c^nu_{lam mu}>=2), this sweeps ALL lam,mu with <= `rows` rows and ALL LR
fillings including c^nu_{lam mu}=1."""
import eng
from eng import *

def all_boards(maxsize, rows=4, minsize=1):
    """yield (lam, mu, nu, board) for every LR filling, c>=1 included."""
    for a in range(1, maxsize+1):
        for c_ in range(1, maxsize+1):
            if max(a, c_) < minsize: continue
            for lam in parts(a, rows):
                for mu in parts(c_, rows):
                    for nu, bs in LR(lam, mu, rows).items():
                        nt = trim(nu)
                        for bb in bs:
                            yield lam, mu, nt, mosaic_of(beta_cm(bb, lam, mu, nt), nt)
