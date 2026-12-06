"""PROVE 12-02 c2: reflection equivariance of the engine. T swaps u_A<->w_A, nests B<->C."""
import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0,'/home/clio/projects/proofs/code-1130c2-Q585-ACM')
from common import *
from wake import tiling
import migrate
from mosaic import protk
from collections import Counter
def Rp(P): return (P[2]+P[3], -P[3], P[0]+P[1], -P[1])
def lin(k): return lambda v: protk(Rp(v), k)
def find_T(b):
    A=b.nest[0]; u,w,X=A['u'],A['w'],A['X']
    for k in range(6):
        L=lin(k)
        if L(u)==w and L(w)==u:
            t=tuple(x-y for x,y in zip(X, L(X)))
            return lambda P,L=L,t=t: tuple(a+c for a,c in zip(L(P),t)), L
    return None, None
def reflect(b):
    T,L=find_T(b); assert T
    nb=object.__new__(migrate.Board); nb.tiles={}; nb.edges={}; nb.nid=0
    idmap={}
    for tid,(kind,vs) in b.tiles.items():
        idmap[tid]=nb.add(kind, tuple(T(v) for v in vs))
    nb.nest=[]
    # A stays A with (i,j)->(j,i); B and C swap
    for s in (0,2,1):
        info=b.nest[s]
        nb.nest.append(dict(X=T(info['X']), u=L(info['w']), w=L(info['u']), pos={(j,i):idmap[t] for (i,j),t in info['pos'].items()}))
    # sanity: packed positions consistent
    for s,info in enumerate(nb.nest):
        for ij,t in info['pos'].items(): assert nb.packed_at(info, nb.tiles[t][1])==ij, (s,ij)
    return nb, T
def mapped_tiling(b,T): return frozenset((k,frozenset(T(v) for v in vs)) for k,vs in b.tiles.values())
def go(b,ij,dvec):
    info=b.nest[0]; t=info['pos'].pop(ij); R,X,ij2,s=b.journey(t,0,unit_dir(dvec)); return X,ij2
def corners(S): return [c for c in S if (c[0]+1,c[1]) not in S and (c[0],c[1]+1) not in S]
import random; random.seed(7)
st=Counter()
def states(b0, walks=3, depth=4):
    yield b0
    for w_ in range(walks):
        b=copy.deepcopy(b0)
        for _ in range(depth):
            cs=corners(set(b.nest[0]['pos']))
            if not cs: break
            x=random.choice(cs); d=b.nest[0][random.choice('uw')]
            go(b,x,d); yield copy.deepcopy(b)
for lam,mu,nt,T0,cc in census(int(sys.argv[1])):
  for b0 in states(mosaic_of(T0,nt)):
    try: rb,T=reflect(b0)
    except AssertionError as ex: st['reflect failed']+=1; continue
    st['boards']+=1
    for x in corners(set(b0.nest[0]['pos'])):
        for tgt in 'BC':
            b1=copy.deepcopy(b0); d1=b0.nest[0]['w'] if tgt=='B' else b0.nest[0]['u']
            r1=go(b1,x,d1)
            b2=copy.deepcopy(rb); d2=rb.nest[0]['u'] if tgt=='B' else rb.nest[0]['w']
            try: r2=go(b2,(x[1],x[0]),d2)
            except Exception as ex: st['reflected journey error '+type(ex).__name__]+=1; continue
            st['n']+=1
            st['E tiling equivariant']+= mapped_tiling(b1,T)==tiling(b2)
            st['landing nest swapped']+= {1:2,2:1}.get(r1[0])==r2[0]
            st['landing cell (i,j)->(j,i)?']+= (r1[1][1],r1[1][0])==r2[1]
for k in sorted(st): print(k,st[k])
