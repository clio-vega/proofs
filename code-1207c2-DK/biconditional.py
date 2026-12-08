"""Is 'g supermodular' <=> 'h inframodular' board by board?  That is DK Thm 3 + its converse.
Plus lesions on the dictionary and on the propagation rule."""
import sys; sys.path.insert(0,'.'); sys.path.insert(0,'/home/clio/projects/proofs/code-1207-Q602b')
from collections import Counter
from boards import all_boards
import dk, engtest as E

def run(N, rows=4):
    st=Counter(); tab=Counter(); ex={}
    for lam,mu,nu,M0 in all_boards(N,rows):
        Fs,imax,jmax=E.sweep_F(M0); T=len(Fs)-1
        n=min(T,imax,jmax)
        if n<2: continue
        st['pyramids']+=1
        g=E.g_of_sweep(Fs,n); h=E.h_of_sweep(Fs,n)
        SM=all(v>=-1e-9 for _,v in dk.supermod_sites(g,n))
        IM=all(v>=-1e-9 for _,v in dk.inframod_sites(h,n))
        tab[(SM,IM)]+=1
        if SM and not IM: ex.setdefault('VIOLATES THM 3',(lam,mu,nu,n))
        if IM and not SM: ex.setdefault('violates converse',(lam,mu,nu,n))
        # ---- LESIONS, scored only where DK's hypothesis holds (so Thm 3 applies) ----
        if SM:
            st['SM boards']+=1
            st['true h inframodular']+=IM
            for nm,hl in (('L-timeflip',E.h_of_sweep(Fs,n,lesion='timeflip')),):
                st[nm+' inframodular']+=all(v>=-1e-9 for _,v in dk.inframod_sites(hl,n))
            gl=E.g_of_sweep(Fs,n,lesion='transpose')
            st['L-gtranspose supermodular']+=all(v>=-1e-9 for _,v in dk.supermod_sites(gl,n))
            # propagation-rule lesions: does the lesioned rule still land on MY h?
            for rule in ('std','swap','min','vertonly'):
                f=dk.propagate(g,n,rule); hp=dk.read_h(f,n)
                st['prop-%s reproduces h'%rule]+=all(k in hp and abs(h[k]-hp[k])<1e-9 for k in h)
                st['prop-%s sites'%rule]+=len(h)
                st['prop-%s ok'%rule]+=sum(1 for k in h if k in hp and abs(h[k]-hp[k])<1e-9)
    return st,tab,ex

for N,rows in ((3,3),(4,3),(4,4)):
    st,tab,ex=run(N,rows)
    print("=== |lam|,|mu| <= %d, <=%d rows ==="%(N,rows))
    print("  contingency (g supermodular, h inframodular):")
    for k in sorted(tab,key=lambda x:(not x[0],not x[1])): print("     SM=%-5s IM=%-5s : %d"%(k[0],k[1],tab[k]))
    for k in sorted(st): print("  %-34s %d"%(k,st[k]))
    for k,v in ex.items(): print("  !!",k,v)
    print()
