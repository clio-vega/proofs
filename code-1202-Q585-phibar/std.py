"""PROVE 12-02 c1. Standard landing tableaux for sending orders R, A, B at each level of a two-row nest.
Test H: S_B = d(S_A), d = Haiman elementary dual equivalence on values {1,2,3} of the reading word.
Lesion: S_B = s_1(S_A) (plain label swap). Uses the same engine as swap1.py (peel)."""
import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0,'/home/clio/projects/proofs/code-1130c2-Q585-ACM')
from common import *
from crys import word_cells
from wake import send
from collections import Counter

def std_tab(Mi, order):
    L,_=peel(Mi, order)
    return {p:k+1 for k,p in enumerate(L)}          # cell -> send index (1-based)

def rw(S): return [S[c] for c in word_cells(S)]

def dual_d(S, i):
    """Haiman elementary dual equivalence on values i-1,i,i+1 (acts on cells). Positions in reading word."""
    w=rw(S); pos={v:k for k,v in enumerate(w)}
    a,b,c=i-1,i,i+1
    S2=dict(S); inv={v:x for x,v in S.items()}
    def swap(u,v): S2[inv[u]]=v; S2[inv[v]]=u
    pa,pb,pc=pos[a],pos[b],pos[c]
    if min(pb,pc)<pa<max(pb,pc): swap(b,c)        # smallest between -> swap the other two
    elif min(pa,pb)<pc<max(pa,pb): swap(a,b)      # largest between -> swap the other two
    return S2                                     # middle between -> identity

def s(S,u,v):
    inv={x:k for k,x in S.items()}; S2=dict(S); S2[inv[u]]=v; S2[inv[v]]=u; return S2

st=Counter(); shown=0
N=int(sys.argv[1]); mn=int(sys.argv[2]) if len(sys.argv)>2 else 1; show=int(sys.argv[3]) if len(sys.argv)>3 else 0
for lam,mu,nt,T,c in census(N,mn):
    if len(lam)!=2: continue
    b0=mosaic_of(T,nt); A=sorted(b0.nest[0]['pos'])
    a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
    if bb==0 or a==bb: continue
    X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0]); y=(a-1,0)
    for i in range(1,bb+1):
        Mi=copy.deepcopy(b0)
        for x in X[:i-1]: send(Mi,x)
        Xi=X[i-1:]; rest=[(c_,0) for c_ in range(a-2,-1,-1)]
        SA=std_tab(Mi,[Xi[0],y]+Xi[1:]+rest)
        SB=std_tab(Mi,[y,Xi[0]]+Xi[1:]+rest)
        contested = [k for k,v in SB.items() if v==1]==[k for k,v in SA.items() if v==1]
        key='c' if contested else 'u'
        st[key+' n']+=1
        st[key+' H0: SB = d_2(SA)']+= SB==dual_d(SA,2)
        w=rw(SA); p={v:k for k,v in enumerate(w)}
        st[key+' pattern '+''.join(str(v) for v in sorted((1,2,3),key=lambda v:p[v]))]+=1
        st[key+' H: SB = s1 d_2(SA)']+= SB==s(dual_d(SA,2),1,2)
        st[key+' lesion SB = s1(SA)']+= SB==s(SA,1,2)
        n=len(SA)
        if n>=3:
            st[key+' H3: SB=s1 d_3 ... ']+= SB==s(dual_d(SA,3),1,2) if n>=4 else 0
        # where does B differ from s1(SA)?
        diff=sorted(k for k in SA if s(SA,1,2)[k]!=SB[k])
        st[key+' #cells differ from s1SA=%d'%len(diff)]+=1
        if contested and shown<show:
            shown+=1
            print('lam',lam,'mu',mu,'nest',A,'level',i)
            print('  cells (reading order):',word_cells(SA))
            print('  SA word',rw(SA),' SB word',rw(SB))
for k in sorted(st): print(k, st[k])
