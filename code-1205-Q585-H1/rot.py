"""PROVE 2026-12-05 c1. H1 by composition: Thm emb applied at Q = rho^{-1} P.
Fresh Sigma (inward BSS switching, written from the definition; does NOT import switch.py / code-1113 sigma)."""
import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0,'/home/clio/projects/proofs/code-1202c2-Q585-J1')
from common import *
from helpers import g_of, fslide
import migrate
from mosaic import protk
from collections import Counter, defaultdict

def rotate(b, src_to_A):
    """Rigid rotation sending nest src_to_A's frame to nest A's position/frame. Returns board with nests renamed so
    that new nest k = image of old nest (src_to_A + k) % 3. Requires the map to be a 120/240-degree rotation."""
    S=b.nest[src_to_A]; A=b.nest[0]
    for k in range(6):
        L=lambda P,k=k: protk(P,k)
        if L(S['u'])==A['u'] and L(S['w'])==A['w']:
            t=tuple(x-y for x,y in zip(A['X'], L(S['X'])))
            Tm=lambda P,L=L,t=t: tuple(a+c for a,c in zip(L(P),t)); break
    else: raise AssertionError('no rotation')
    nb=object.__new__(migrate.Board); nb.tiles={}; nb.edges={}; nb.nid=0; idmap={}
    for tid,(kind,vs) in b.tiles.items(): idmap[tid]=nb.add(kind, tuple(Tm(v) for v in vs))
    nb.nest=[]
    for kk in range(3):
        info=b.nest[(src_to_A+kk)%3]
        nb.nest.append(dict(X=Tm(info['X']), u=L(info['u']), w=L(info['w']), pos={ij:idmap[t] for ij,t in info['pos'].items()}))
    # the renamed frames must be the board's own standard frames: compare with the original board's frames at those corners
    for kk in range(3):
        o=b.nest[kk]; n=nb.nest[kk]
        assert (n['X'],n['u'],n['w'])==(o['X'],o['u'],o['w']), ('frame mismatch',kk,k)
    for s,info in enumerate(nb.nest):
        for ij,t in info['pos'].items(): assert nb.packed_at(info, nb.tiles[t][1])==ij
    return nb, k

# ---------- fresh tableau combinatorics, (c,r) = (column,row), French
def sslide_in(T, h):
    """inward jdt slide of semistandard T into hole h; tie -> vertical neighbour moves. returns (T', vacated)"""
    T=dict(T)
    while True:
        rt=(h[0]+1,h[1]); up=(h[0],h[1]+1)
        c=[x for x in (rt,up) if x in T]
        if not c: return T,h
        x = c[0] if len(c)==1 else (up if T[up]<=T[rt] else rt)
        T[h]=T.pop(x); h=x
def sslide_in_lesion(T, h):
    T=dict(T)
    while True:
        rt=(h[0]+1,h[1]); up=(h[0],h[1]+1)
        c=[x for x in (rt,up) if x in T]
        if not c: return T,h
        x = c[0] if len(c)==1 else (up if T[up]<T[rt] else rt)
        T[h]=T.pop(x); h=x
def u_of(mu):  # u_mu: row r carries r+1
    return {(c,r):r+1 for r,m in enumerate(mu) for c in range(m)}
def sigma_fresh(T, mu, slide=sslide_in):
    """BSS switch (u_mu, T): process u_mu cells in decreasing std order (largest label first, within label east first),
    slide T into each; the vacated cell gets the label. Returns (T rectified, Sigma(T))."""
    U=u_of(mu); order=sorted(U, key=lambda c:(-U[c], -c[0]))
    out={}
    for c in order:
        T,e=slide(T,c); out[e]=U[c]
    return T,out
def stdz(g):
    o=sorted(g,key=lambda c:(g[c],c[0])); return {c:k+1 for k,c in enumerate(o)}
def outward(G, mu):
    """Cor c2all form: forward slides of standard G into the u_mu cells in (largest first) order; label vacated."""
    U=u_of(mu); order=sorted(U, key=lambda c:(-U[c], -c[0])); g=dict(G); V={}
    for c in order:
        g,e=fslide(g,c); V[e]=U[c]
    return V
nm=norm
if __name__=='__main__':
    N=int(sys.argv[1]); MN=int(sys.argv[2]) if len(sys.argv)>2 else 1
    st=Counter(); cells=defaultdict(list)
    for lam,mu,nt,T,c in census(N,MN):
        P=mosaic_of(T,nt); key=(lam,mu,nt)
        _,K=readout(P,0,-1,'S'); _,PG=readout(P,1,-1,'W')
        st['n']+=1
        st['sanity kappa(P)=T']+= nm(K)==nm(T)
        try: Q,k=rotate(P,1)
        except AssertionError as ex: st['R0 FAIL '+str(ex)[:30]]+=1; continue
        st['R0 ok']+=1; st['rot k=%d'%k]+=1
        gQ=g_of(Q)
        st['R1 g(Q)=kappa(P)']+= nm(gQ)==nm(K)
        _,a=readout(Q,0,-1,'W'); _,bb=readout(Q,0,1,'N')
        st['R2a R_iii(Q)=PhiG(P)']+= nm(a)==nm(PG); st['R2b R_ii(Q)=PhiG(P)']+= nm(bb)==nm(PG)
        _,S=sigma_fresh(K,mu); st['R3 PhiG=Sigma_fresh(kappa)']+= nm(S)==nm(PG)
        st['R3 outward j_std(kappa)(u_mu)=PhiG']+= nm(outward(stdz(K),mu))==nm(PG)
        st['R4 R_ii(Q) = j_{std g(Q)}(u_mu)+t']+= nm(outward(stdz(gQ),mu))==nm(bb)
        _,SL=sigma_fresh(K,mu,sslide_in_lesion); st['C3 lesion tie->horizontal equals PhiG']+= nm(SL)==nm(PG)
        try:
            Q2,_=rotate(P,2); st['C2 wrong rotation g=kappa']+= nm(g_of(Q2))==nm(K); st['C2 n']+=1
        except Exception as ex: st['C2 error '+type(ex).__name__]+=1
        cells[key].append((T,PG))
    for key,L in cells.items():
        st['cells']+=1
        for i,(T,PG) in enumerate(L):
            for j,(T2,_) in enumerate(L):
                if i==j: continue
                st['C1 informative']+=1; st['C1 Sigma(other T)=PhiG']+= nm(sigma_fresh(T2,key[1])[1])==nm(PG)
    for k_,v in sorted(st.items()): print(k_,v)
