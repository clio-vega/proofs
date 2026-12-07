"""Does the Corollary (l.355) really need C^2=id?  Two routes:
  Route B (what REVIEW 12-06 c2 read):  Sigma o bQ = Sigma o Sigma o bCM = bCM   [Sigma^2=id]
                                        bQ o C    = bCM o C o C      = bCM      [C^2=id]
  Route A (H2 at the SWAPPED triple):   Sigma^lam o bCM^{mu,lam,nu} = bCM^{lam,mu,nu} o C_{mu,lam}
                                        gives Sigma o bQ = bQ o C with NO involution.
Test all four quantities on the 460 range; also test H2 at the swapped triple.
"""
import sys
sys.path.insert(0,'/home/clio/projects/reviews/code-1206c2-review-betaQ')

import fresh as F          # review harness: beta_CM, beta_Q, Sigma
import importlib.util
spec=importlib.util.spec_from_file_location("H","/home/clio/projects/proofs/code-1205c2-Q585-H2/fresh.py")
H=importlib.util.module_from_spec(spec); spec.loader.exec_module(H)
from census import triples

def d2rows(T):
    R={}
    for (r,c),v in T.items(): R.setdefault(r,{})[c]=v
    return [[R[r][c] for c in sorted(R[r])] for r in sorted(R)]

n=4
tot=0; st={k:0 for k in ('H2 swapped','Sigma o bQ == bQ o C','bQ o C == bCM (needs C^2)','Sigma^2 bCM == bCM')}
for (lam,mu,nu) in triples(7,4):
    if not lam or not mu: continue
    for b in F.hypothesis_set(lam,mu,nu,n):
        tot+=1
        T   = F.beta_CM(b,lam,mu,nu)                   # LR(nu/mu; lam)
        bQ  = F.beta_Q(b,lam,mu,nu)                    # LR(nu/lam; mu)
        # C(b (x) u_mu) = c' (x) u_lam
        cp,bp = H.hk({(r,c):v for r,row in enumerate(b) for c,v in enumerate(row)},
                     H.can(mu), lam, mu, n)
        cprows = d2rows(cp)
        assert tuple(len(r) for r in cprows)==mu and d2rows(bp)==F.canon(lam)
        # H2 at the swapped triple (mu,lam,nu):  Sigma^lam(bCM^{mu,lam,nu}(c')) == bCM^{lam,mu,nu}(C_{mu,lam} c')
        Tsw = F.beta_CM(cprows, mu, lam, nu)           # LR(nu/lam; mu)
        b2,c2 = H.hk(cp, H.can(lam), mu, lam, n)       # C_{mu,lam}(c' (x) u_lam) = b'' (x) u_mu
        st['H2 swapped'] += (F.Sigma(Tsw, lam)[0] == F.beta_CM(d2rows(b2), lam, mu, nu))
        # the Corollary's conclusion, directly
        bQ_sw = F.beta_Q(cprows, mu, lam, nu)          # LR(nu/mu; lam)
        st['Sigma o bQ == bQ o C'] += (F.Sigma(bQ, lam)[0] == bQ_sw)
        # Route-B ingredients
        st['bQ o C == bCM (needs C^2)'] += (bQ_sw == T)
        st['Sigma^2 bCM == bCM'] += (F.Sigma(F.Sigma(T,mu)[0], lam)[0] == T)
for k,v in st.items(): print("%-28s %d/%d"%(k,v,tot))
