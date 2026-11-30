"""Each extremal-chain step R -> s_i R: verify the processing orders are  P X Y W  vs  P Y X W  with X = domino tops
(label i+1 in R), Y = singles (label i in R, label i+1 in s_i R), W = domino bottoms + lower letters.
Then compare landings of X and Y under XY vs YX, and the tiling right after XY vs YX."""
from chain import *
from collections import Counter
def tiling(b): return frozenset((k,frozenset(vs)) for k,vs in b.tiles.values())
st3=Counter()
for lam,mu,nt,T,c in census(int(sys.argv[1])):
    b_=mosaic_of(T,nt); A=set(b_.nest[0]['pos']); l=len(lam)
    R={x:x[1]+1 for x in A}
    for i in reversed(w0_word(l)):
        R2=s(R,i); w1=strip_order(R); w2=strip_order(R2)
        X=[x for x in w1 if R[x]==i+1]; Y=[x for x in w1 if R[x]==i and R2[x]==i+1]
        P=[x for x in w1 if R[x]>i+1]
        ok = w1==P+X+Y+w1[len(P)+len(X)+len(Y):] and w2==P+Y+X+w1[len(P)+len(X)+len(Y):]
        st3['steps']+=1; st3['orders = PXYW vs PYXW']+=ok
        st3['Y empty']+= not Y; st3['X empty']+= not X
        if ok and X and Y:
            n=len(P); bx1,b1=peel(b_,P+X+Y); bx2,b2=peel(b_,P+Y+X)
            LX1=set(bx1[n:n+len(X)]); LY1=set(bx1[n+len(X):]); LY2=set(bx2[n:n+len(Y)]); LX2=set(bx2[n+len(Y):])
            st3['nontrivial']+=1
            st3['same tiling after XY/YX']+= tiling(b1)==tiling(b2)
            st3['L(X) same set']+= LX1==LX2
            st3['L(X)_XY subset L(XuY)_YX']+= LX1<=LX2|LY2
            st3['same union']+= LX1|LY1==LX2|LY2
        R=R2
print(dict(st3))
