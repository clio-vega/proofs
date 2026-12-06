"""(LR1) if r != c then sh(z->(T<-a)) = alpha + r + c.
   (LR2) if r == c =: h=(p,q) then sh(z->(T<-a)) = alpha + h + h' with h' in {(p,q+1),(p+1,q)}.
Row insertion T<-a and column insertion z->T."""
import itertools, collections
from core import *

def rowins(P, x):
    P=[list(r) for r in P]; r=0
    while True:
        if r==len(P): P.append([x]); return P,(r,0)
        row=P[r]; j=None
        for i,y in enumerate(row):
            if y>x: j=i; break
        if j is None: row.append(x); return P,(r,len(row)-1)
        row[j],x = x,row[j]; r+=1

def colins(P, x):
    """column insertion: x into column 0; bumps the topmost entry >= x"""
    P=[list(r) for r in P]; d=0
    while True:
        col=[(i,P[i][d]) for i in range(len(P)) if len(P[i])>d]
        j=None
        for i,y in col:
            if y>=x: j=i; break
        if j is None:
            i=len(col)
            if i==len(P): P.append([x])
            else: P[i].append(x)
            return P,(i,d)
        P[j][d],x = x,P[j][d]; d+=1

def shp(P): return trim(tuple(len(r) for r in P))

st=collections.Counter(); ex=[]
for n in [2,3,4]:
    for L in range(0,6):
        for u in itertools.product(range(1,n+1), repeat=L):
            P,_=rsk(list(u)); al=shp(P)
            for a in range(1,n+1):
                Pa,r = rowins(P,a)
                for z in range(1,n+1):
                    Pz,c = colins(P,z)
                    Pza,hp = colins(Pa,z)
                    Pz_a,hp2 = rowins(Pz,a)
                    st['commute']+= (Pza==Pz_a)
                    de=shp(Pza); st['tot']+=1
                    if r!=c:
                        st['LR1 tot']+=1
                        pred=tuple(max(x,y) for x,y in zip(al+(0,)*9, al+(0,)*9))
                        bb=list(al)+[0]*9; bb[r[0]]+=1
                        gg=list(al)+[0]*9; gg[c[0]]+=1
                        st['LR1 ok']+= (de==trim(tuple(max(x,y) for x,y in zip(bb,gg))))
                    else:
                        st['LR2 tot']+=1
                        p,q=r
                        ok = (hp==(p,q+1) or hp==(p+1,q))
                        st['LR2 ok']+= ok
                        st['LR2 right']+= (hp==(p,q+1)); st['LR2 below']+= (hp==(p+1,q))
                        if not ok and len(ex)<3: ex.append((u,a,z,al,r,hp))
for k,v in sorted(st.items()): print('%-12s %d'%(k,v))
print(ex)
