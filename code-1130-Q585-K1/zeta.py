"""On each extremal-chain step, the landed block region zeta' (B side, + induced frame):
#columns with 2 cells (dominoes) vs b (= # of (i+1)'s in the hw block), and the 2-letter LR multiplicity c^{zeta'}_{(a,b)}."""
from chain import *
from collections import Counter
def two_letter_lr_count(cells, a, b):
    from flock import lr_tableaux
    return len(lr_tableaux(set(cells),(a,b) if b else (a,)))
st2=Counter()
for lam,mu,nt,T,c in census(int(sys.argv[1])):
    b_=mosaic_of(T,nt); A=set(b_.nest[0]['pos']); l=len(lam)
    R={x:x[1]+1 for x in A}
    for i in reversed(w0_word(l)):
        Z=Zof(b_,R); blk={x:v for x,v in Z.items() if v in (i,i+1)}
        a=sum(1 for v in blk.values() if v==i); bb=sum(1 for v in blk.values() if v==i+1)
        if a<bb:  # R's block is hw so a>=b; record anyway
            st2['a<b?']+=1
        cols=Counter(x[0] for x in blk); dom=sum(1 for k in cols.values() if k==2)
        st2['steps']+=1; st2['dom(zeta)=b']+= sum(1 for k in Counter(x[0] for x,v in R.items() if v in (i,i+1)).values() if k==2)==bb
        st2["dom(zeta')=b"]+= dom==bb
        m=two_letter_lr_count(blk.keys(),max(a,bb),min(a,bb)); st2['mult %d'%m]+=1
        R=s(R,i)
print(dict(st2))
