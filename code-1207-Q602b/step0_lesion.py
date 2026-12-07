"""Lesions for STEP 0: does the C^2=id test have teeth?
 (a) 'noxi_c' : drop xi on one factor.   (c) 'order' : do not transpose the factors."""
import sys
sys.path.insert(0,'/home/clio/projects/proofs/code-1205c2-Q585-H2')
import fresh as H
def Cv(b,c,lam,mu,n,v): return H.hk(b,c,lam,mu,n,variant=v)
for v in ('noxi_c','order'):
    tot=ok=err=0
    for sn in range(0,8):
        for nu in H.partitions(sn,4):
            for sl in range(1,sn+1):
                for lam in H.partitions(sl,4):
                    for mu in H.partitions(sn-sl,4):
                        if not mu: continue
                        um=H.can(mu)
                        for b in H.ssyt_skew(lam,(),4):
                            w=H.read(b)+H.read(um)
                            if not H.is_lattice_suffixes(w): continue
                            if H.content({(99,i):x for i,x in enumerate(w)},4)!=H.pad(nu,4): continue
                            tot+=1
                            try:
                                cp,bp=Cv(b,um,lam,mu,4,v)
                                b2,c2=Cv(cp,bp,mu,lam,4,v)
                                ok += (b2==b and c2==um)
                            except Exception: err+=1
    print("lesion %-8s  C^2==id holds on %d/%d  (%d raised)"%(v,ok,tot,err))
