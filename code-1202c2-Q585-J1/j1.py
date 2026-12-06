"""PROVE 12-02 c2. Test [J_A^1]: g(M) := readout of the C flock (orientation -1*(u_C,w_C), direction 'S') migrated into
nest A, at nest-A positions (i,j) [row j, column i]. Claim J1: g(M_c) = forward slide of g(M) into the sent corner c.
Lesions: L1 slide into a different inner corner; L2 no-op (g(M_c) = g(M)).  Also D0 checks (semistandard, theta straight)."""
import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0,'/home/clio/projects/proofs/code-1130c2-Q585-ACM')
sys.path.insert(0,'/home/clio/projects/proofs/code-1202-Q585-phibar')
from common import *
from wake import send
def syts(shape_cells):
    cells=list(shape_cells); n=len(cells); out=[]
    def rec(P,k):
        if k>n: out.append(dict(P)); return
        for c in cells:
            if c in P: continue
            i,j=c
            if (i>0 and (i-1,j) not in P) or (j>0 and (i,j-1) not in P): continue
            P[c]=k; rec(P,k+1); del P[c]
    rec({},1); return out
from collections import Counter

SGN, DIR = (int(sys.argv[3]), sys.argv[4]) if len(sys.argv)>4 else (-1,'S')
def g_of(board):
    b=copy.deepcopy(board); u,w=b.nest[2]['u'],b.nest[2]['w']
    E_=tuple(SGN*a for a in u); N_=tuple(SGN*a for a in w)
    fl=unique_flock(b,2,E_,N_)
    dst,out,fr_,boxes,s_=migrate_flock(b,2,fl,E_,N_,DIR)
    assert dst==0
    return {ij:out[t] for ij,t in b.nest[0]['pos'].items() if t in out}

def semistd(g):  # row j, column i: weak along i, strict along j
    return all(((i+1,j) not in g or g[(i+1,j)]>=v) and ((i,j+1) not in g or g[(i,j+1)]>v) for (i,j),v in g.items())

def fslide(g, c):
    """forward slide of semistandard g (row j, col i) into hole c; returns (new g, vacated cell)"""
    g=dict(g); h=c
    while True:
        rt=(h[0]+1,h[1]); up=(h[0],h[1]+1)
        cand=[x for x in (rt,up) if x in g]
        if not cand: return g,h
        if len(cand)==2:
            x = up if g[up]<=g[rt] else rt     # tie -> vertical neighbour moves
        else: x=cand[0]
        g[h]=g.pop(x); h=x

def corners(nu):
    return [c for c in nu if (c[0]+1,c[1]) not in nu and (c[0],c[1]+1) not in nu]

st=Counter(); N=int(sys.argv[1]); mn=int(sys.argv[2]) if len(sys.argv)>2 else 1
for lam,mu,nt,T0,cc in census(N,mn):
    if len(lam)!=2: continue
    b0=mosaic_of(T0,nt); A=sorted(b0.nest[0]['pos'])
    a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
    if bb==0 or a==bb: continue
    X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0])
    for lv in range(1,bb+1):
        Mi=copy.deepcopy(b0)
        for x in X[:lv-1]: send(Mi,x)
        nest=set(Mi.nest[0]['pos'])
        for P in syts(nest):
            order=sorted(P,key=lambda c:-P[c]); M=copy.deepcopy(Mi)
            g=g_of(M); nu=set(nest)
            st['D0 boards']+=1; st['D0 semistd']+=semistd(g)
            th=nu|set(g); st['D0 theta straight & disjoint']+= (not (nu&set(g))) and Board.is_ideal(th)
            for c in order:
                assert c in corners(nu)
                pred,e=fslide(g,c)
                send(M,c); nu.discard(c)
                g2=g_of(M)
                st['J1 sends']+=1; st['J1 g(M_c)==slide(g,c)']+= g2==pred
                st['trivial slide (vacated==c)']+= e==c
                st['L2 informative']+= g2!=g; st['L2 no-op holds (informative)']+= (g2==g)  # always false if informative
                others=[d for d in corners(nu|{c}) if d!=c]
                if others:
                    st['L1 informative']+=1
                    st['L1 wrong-corner slide matches']+= any(fslide(g,d)[0]==g2 for d in others)
                if g2!=pred and st['shown']<3:
                    st['shown']+=1; print('FAIL nu',sorted(nu|{c}),'c',c,'\n g ',sorted(g.items()),'\n g2',sorted(g2.items()),'\n pr',sorted(pred.items()))
                g=g2
for k in sorted(st): print(k,st[k])
