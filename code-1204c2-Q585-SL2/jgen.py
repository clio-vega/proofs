"""PROVE 2026-12-04 c2. Cor c2J on ALL nest shapes (j2.py tested only two-row). For every census mosaic b (nest A = alpha
straight, any number of rows), G = std g_of(b); for every SSYT R on alpha: engine Z(R) vs J(R)=chi(j_G(R)) computed by
forward slides of G into the sent cells (Cor c2all), destandardised by R. Lesions: transpose; G of another mosaic; reverse."""
import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0,'/home/clio/projects/proofs/code-1202c2-Q585-J1')
from common import *
from crys import *
from helpers import fslide, g_of
from collections import Counter, defaultdict
N=int(sys.argv[1]); MN=int(sys.argv[2]) if len(sys.argv)>2 else 1
def stdz(g):
    o=sorted(g,key=lambda c:(g[c],c[0])); return {c:k+1 for k,c in enumerate(o)}
def J(G, order, R):
    g=dict(G); V={}
    for c in order:
        g,e=fslide(g,c); V[e]=R[c]
    return V
def fit(Z,V,tr=False):
    """translation t with {e(+transpose)+t : v} == Z, else None"""
    if len(Z)!=len(V): return None
    tf=(lambda e:(e[1],e[0])) if tr else (lambda e:e)
    z=min(Z)
    for e in V:
        t=(z[0]-tf(e)[0],z[1]-tf(e)[1])
        W={(tf(x)[0]+t[0],tf(x)[1]+t[1]):v for x,v in V.items()}
        if W==Z: return t
    return None
st=Counter(); byl=Counter(); Gs=defaultdict(list); recs=[]
for lam,mu,nt,T,c in census(N,MN):
    b=mosaic_of(T,nt); A=set(b.nest[0]['pos']); l=len(lam)
    if l<2: continue
    G=stdz(g_of(b)); key=(lam,mu,nt)
    rows=[]
    for R in ssyt(A,l):
        w=strip_order(R); boxes,_=peel(b,w)
        Z={bx:R[x] for bx,x in zip(boxes,w)}
        rows.append((R,w,Z))
    ts=set(); ok=True; okT=False; okR=True
    for R,w,Z in rows:
        t=fit(Z,J(G,w,R))
        if t is None: ok=False
        else: ts.add(t)
    tT=set(); okT=True
    for R,w,Z in rows:
        t=fit(Z,J(G,w,R),tr=True)
        if t is None: okT=False
        else: tT.add(t)
    good = ok and len(ts)==1
    st['boards']+=1; byl[(l,'boards')]+=1; byl[(l,'P1 one t, all R')]+=good
    st['R total']+=len(rows); byl[(l,'R')]+=len(rows)
    st['lesion transpose fits all R']+= okT and len(tT)==1
    st['t values']=0
    recs.append((key,b,G,rows,ts))
    Gs[key].append(G)
# lesion L-G: G from another mosaic of the same cell
for key,b,G,rows,ts in recs:
    others=[H for H in Gs[key] if H!=G]
    if not others: continue
    H=others[0]
    if set(H)!=set(G): st['L-G: other G different support (skip)']+=1; continue
    st['L-G informative boards']+=1
    tt=set(); ok=True
    for R,w,Z in rows:
        t=fit(Z,J(H,w,R))
        if t is None: ok=False; break
        tt.add(t)
    st['L-G fits']+= ok and len(tt)==1
from collections import Counter as C2
tv=C2()
for key,b,G,rows,ts in recs:
    if len(ts)==1: tv[(b.d if hasattr(b,'d') else None, next(iter(ts)))]+=1
print('by rows:',dict(sorted(byl.items())))
print(dict(st))
print('distinct t:',len(set(t for (_,t) in tv)), list(tv.items())[:8])
