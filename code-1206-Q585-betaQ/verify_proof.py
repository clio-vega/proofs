"""Verify the internal claims of the (LR2) proof:
  C1  row route of a in T lives in columns >= q   (c_m >= q for m < p)
  C2  col route of z in T lives in rows    >= p   (r_d >= p for d < q)
  C3  hence rows 0..p-1 of T'' = z->T agree with T, and a's route in T''
      agrees with its route in T on rows 0..p-1
  C4  dichotomy: y_{p-1} >= w_{q-1}  <=>  h' = (p,q+1)
  C5  y_{p-1} <  w_{q-1}  =>  alpha_{p+1} = q  and  r_{q-1} >= p+1
"""
import itertools, collections
from core import *
from lr2 import rowins, colins, shp

def rowroute(P, x):
    P=[list(r) for r in P]; r=0; route=[]; vals=[x]
    while True:
        if r==len(P): P.append([x]); return P,(r,0),route,vals
        row=P[r]; j=None
        for i,y in enumerate(row):
            if y>x: j=i; break
        if j is None: row.append(x); return P,(r,len(row)-1),route,vals
        route.append((r,j)); row[j],x = x,row[j]; vals.append(x); r+=1

def colroute(P, x):
    P=[list(r) for r in P]; d=0; route=[]; vals=[x]
    while True:
        col=[(i,P[i][d]) for i in range(len(P)) if len(P[i])>d]
        j=None
        for i,y in col:
            if y>=x: j=i; break
        if j is None:
            i=len(col)
            if i==len(P): P.append([x])
            else: P[i].append(x)
            return P,(i,d),route,vals
        route.append((j,d)); P[j][d],x = x,P[j][d]; vals.append(x); d+=1

st=collections.Counter()
for n in [2,3,4]:
  for L in range(0,6):
    for u in itertools.product(range(1,n+1), repeat=L):
        P,_=rsk(list(u)); al=shp(P)
        for a in range(1,n+1):
            Pa,r,Rroute,Rvals = rowroute(P,a)
            for z in range(1,n+1):
                Pz,c,Croute,Cvals = colroute(P,z)
                if r!=c: continue
                p,q=r; st['LR2 cases']+=1
                st['C1']+= all(cc>=q for (_,cc) in Rroute)
                st['C2']+= all(rr>=p for (rr,_) in Croute)
                st['C3 rows<p equal']+= all(Pz[m]==P[m] for m in range(min(p,len(P))))
                _,hp,R2,V2 = rowroute(Pz,a)
                st['C3 route agrees']+= (R2[:p]==Rroute[:p])
                yp = Rvals[-1]                       # value entering row p
                wq = Pz[p][q]                        # entry placed at (p,q) by col ins
                st['C4 =>']+= ((yp>=wq) == (hp==(p,q+1)))
                st['C4 <=']+= ((yp< wq) == (hp==(p+1,q)))
                if yp<wq:
                    st['C5 tot']+=1
                    alp1 = len(P[p+1]) if p+1<len(P) else 0
                    st['C5 alpha_{p+1}==q']+= (alp1==q)
                    st['C5 r_{q-1}>=p+1']+= (q==0 or Croute[-1][0]>=p+1)
for k,v in sorted(st.items()): print('%-22s %d'%(k,v))
