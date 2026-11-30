"""Step 0, PROVE 2026-11-30 c2. ACM 2501.01947's LR commuter rho, implemented from its OWN definition, by a mechanism
independent of the bracket rule used for hw in K1:
  * rotate  (AZCOMA.tex l.677-695): bullet(T) = rotate pi, complement i -> d-i+1.
  * rho = bullet e = e bullet (Thm fundamentalrev, l.1793); Remark after it (l.1798-1801):
        T^{bullet e} = [Y(nu)]_K  cap  [T^bullet]_dK,
    i.e. the unique LR tableau dual-equivalent to bullet(T).
  Dual equivalence is tested by equality of RSK RECORDING tableaux Q of standardised reading words
  (dual-Knuth moves on a word are Knuth moves on its inverse, which preserve P(pi^{-1}) = Q(pi)).
PREDICTION (written before running): rho(R_ii(P)) == kappa(P) on 449/449 (this is K1 under the identification
rho = hw o revrot, ACM eq.(bullet)); and rho == hw o revrot as tableau maps on 449/449 (consistency of the two mechanisms).
CONTROLS (predicted 0 or near 0): bullet alone (rotation, no reversal) == kappa; e alone (lw of R_ii's own component) ==
kappa; rho of a different mosaic's R_ii in the same cell == kappa.
"""
import sys, time
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1')
from common import *
from crys import word_cells, f as f_op

def bullet(T, d): return {(-c,-r): d+1-v for (c,r),v in T.items()}

def std_word(T):
    w=[T[x] for x in word_cells(T)]
    order=sorted(range(len(w)), key=lambda k:(w[k],k))
    s=[0]*len(w)
    for rank,k in enumerate(order): s[k]=rank+1
    return s

def rsk_Q(perm):
    P=[];Q=[]
    for t,x in enumerate(perm,1):
        r=0
        while True:
            if r==len(P): P.append([x]); Q.append([t]); break
            row=P[r]; j=next((j for j,y in enumerate(row) if y>x),None)
            if j is None: row.append(x); Q[r].append(t); break
            row[j],x=x,row[j]; r+=1
    return tuple(map(tuple,Q))

def is_lattice(T):
    cnt={}
    for x in word_cells(T)[::-1]:   # lattice: every suffix?  use reverse reading word prefixes
        v=T[x]; cnt[v]=cnt.get(v,0)+1
        if v>1 and cnt[v]>cnt.get(v-1,0): return False
    return True

def skew_ssyt(cells, content):
    """all SSYT (French: rows weakly incr W->E, columns strictly incr S->N) on a cell set with given content"""
    cells=sorted(cells,key=lambda x:(x[1],x[0])); out=[]; T={}; rem=list(content)
    def rec(k):
        if k==len(cells): out.append(dict(T)); return
        c,r=cells[k]; lo=1
        if (c-1,r) in T: lo=max(lo,T[(c-1,r)])
        if (c,r-1) in T: lo=max(lo,T[(c,r-1)]+1)
        for v in range(lo,len(rem)+1):
            if rem[v-1]==0: continue
            # cell (c+1,r) if present must be >= v: fine later; cell above must be > v: checked later
            rem[v-1]-=1; T[(c,r)]=v; rec(k+1); rem[v-1]+=1
        T.pop((c,r),None)
    rec(0); return out

def rho(T, d):
    B=bullet(T,d); qB=rsk_Q(std_word(B))
    content=[0]*d
    for v in T.values(): content[v-1]+=1
    cands=[S for S in skew_ssyt(B.keys(), content) if is_lattice(S) and rsk_Q(std_word(S))==qB]
    return cands

if __name__=='__main__':
    st={}; t0=time.time()
    def bump(k,c=True): st[k]=st.get(k,0)+bool(c)
    cellbuf={}
    for lam,mu,nt,T,c in census(6,6):
        b=mosaic_of(T,nt)
        _,Rii=readout(b,0,1,'N'); _,K=readout(b,0,-1,'S')
        l=len(lam); Rn=dict(Rii); Kn=norm(K)
        cands=rho(Rn,l)
        bump('n'); bump('rho unique',len(cands)==1)
        r=norm(cands[0]) if cands else None
        bump('rho(Rii)=kappa  [K1 via ACM rho]', r==Kn)
        bump('rho = hw o revrot', r==norm(hw(revrot(Rn,l))))
        bump('ctl: bullet(Rii)=kappa', norm(bullet(Rn,l))==Kn)
        lw=Rn
        while True:
            moved=False
            for i in range(1,l):
                g=f_op(lw,i)
                if g is not None: lw=g; moved=True
            if not moved: break
        bump('ctl: e(Rii)=lw =kappa', norm(lw)==Kn)
        cellbuf.setdefault((lam,mu,nt),[]).append((Kn,r))
    for key,L in cellbuf.items():
        for i,(k,r) in enumerate(L): bump('ctl: rho(other Rii)=kappa', L[(i+1)%len(L)][1]==k)
    print(st,'%.0fs'%(time.time()-t0))
