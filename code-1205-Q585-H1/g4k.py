"""Step 1 (G4-with-K): Sigma constant on crystal components of the OUTER tableau: Sigma(e_i X)=Sigma(X), Sigma(f_i X)=Sigma(X).
Fresh: own partitions, own SSYT enumeration on skew shapes, own bracket e_i/f_i (French rows top->bottom, W->E; i+1 opens, i closes),
own inward Sigma (copied semantics from the G4 tex definition; tie -> north). Lesion: bracket direction reversed (i opens, i+1 closes)."""
import sys, itertools
from collections import Counter
def parts(n, rows):
    def rec(n, mx, k):
        if n==0: yield (); return
        if k==0: return
        for p in range(min(n,mx),0,-1):
            for r in rec(n-p,p,k-1): yield (p,)+r
    return list(rec(n,n,rows))
def cells(nu, ka): return [(c,r) for r,m in enumerate(nu) for c in range(ka[r] if r<len(ka) else 0, m)]
def ssyt(nu, ka, l):
    cs=sorted(cells(nu,ka), key=lambda x:(x[1],x[0])); out=[]
    def rec(k,T):
        if k==len(cs): out.append(dict(T)); return
        c,r=cs[k]
        lo=1
        if (c-1,r) in T: lo=max(lo,T[(c-1,r)])
        if (c,r-1) in T: lo=max(lo,T[(c,r-1)]+1)
        for v in range(lo,l+1):
            T[(c,r)]=v; rec(k+1,T); del T[(c,r)]
    rec(0,{}); return out
def word(T): return sorted(T, key=lambda x:(-x[1],x[0]))
def unmatched(T,i,opener,closer):
    st=[]; un_close=[]
    for x in word(T):
        v=T[x]
        if v==opener: st.append(x)
        elif v==closer:
            if st: st.pop()
            else: un_close.append(x)
    return st, un_close   # unmatched openers (in order), unmatched closers
def e(T,i,rev=False):
    op,cl=(i+1,i) if not rev else (i,i+1)
    uo,uc=unmatched(T,i,op,cl)
    if rev:  # lesion: flip leftmost unmatched i+1, now a closer
        if not uc: return None
        T=dict(T); T[uc[0]]=i; return T
    if not uo: return None
    T=dict(T); T[uo[0]]=i; return T
def f(T,i):
    uo,uc=unmatched(T,i,i+1,i)
    if not uc: return None
    T=dict(T); T[uc[-1]]=i+1; return T
def semistd(T): return all(((c+1,r) not in T or T[(c+1,r)]>=v) and ((c,r+1) not in T or T[(c,r+1)]>v) for (c,r),v in T.items())
def slide(T,h):
    T=dict(T)
    while True:
        rt=(h[0]+1,h[1]); up=(h[0],h[1]+1); cand=[x for x in (rt,up) if x in T]
        if not cand: return T,h
        x=cand[0] if len(cand)==1 else (up if T[up]<=T[rt] else rt)
        T[h]=T.pop(x); h=x
def Sigma(X, ka):
    U={(c,r):r+1 for r,m in enumerate(ka) for c in range(m)}; out={}
    for c in sorted(U,key=lambda c:(-U[c],-c[0])):
        X,z=slide(X,c); out[z]=U[c]
    return tuple(sorted(out.items()))
def hw(T):
    m=max(T.values()) if T else 0
    while True:
        for i in range(1,m):
            T2=e(T,i)
            if T2 is not None: T=T2; break
        else: return T
def lw(T,l):
    while True:
        for i in range(1,l):
            T2=f(T,i)
            if T2 is not None: T=T2; break
        else: return T
NMAX=int(sys.argv[1]); L=3
st=Counter()
for n in range(1,NMAX+1):
  for k in range(1,n):
    for nu in parts(n,4):
      for ka in parts(k,4):
        if len(ka)>len(nu) or any(ka[r]>nu[r] for r in range(len(ka))): continue
        for X in ssyt(nu,ka,L):
            s=Sigma(X,ka); st['X']+=1
            for i in range(1,L):
                Y=e(X,i)
                if Y is not None:
                    st['e defined']+=1; st['e semistd']+=semistd(Y); st['Sigma(e_i X)=Sigma(X)']+= Sigma(Y,ka)==s
                Y=f(X,i)
                if Y is not None:
                    st['f defined']+=1; st['Sigma(f_i X)=Sigma(X)']+= Sigma(Y,ka)==s
                    st['e_i f_i X = X']+= e(Y,i)==X
                Y=e(X,i,rev=True)
                if Y is not None and semistd(Y) and Y!=X:
                    st['LESION rev-bracket informative']+=1; st['LESION Sigma equal']+= Sigma(Y,ka)==s
            st['Sigma(hw X)=Sigma(X)']+= Sigma(hw(X),ka)==s
            st['VOID-CHECK Sigma(lw X)=Sigma(X) (exponent -1 lesion)']+= Sigma(lw(X,L),ka)==s
for k_,v in sorted(st.items()): print(k_,v)
