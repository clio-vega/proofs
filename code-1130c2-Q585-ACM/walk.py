import sys
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1')
from common import *
from crys import unmatched, word_cells
from collections import Counter
st=Counter(); ex=[]
N=int(sys.argv[1]); mn=int(sys.argv[2]) if len(sys.argv)>2 else 1
def match_partner(T):
    """map matched 1-cell -> its 2-cell (bracket rule)"""
    stack=[]; mp={}
    for x in word_cells(T):
        if T[x]==2: stack.append(x)
        elif stack: mp[x]=stack.pop()
    return mp
for lam,mu,nt,T,c in census(N,mn):
    if len(lam)!=2: continue
    b_=mosaic_of(T,nt); A=sorted(b_.nest[0]['pos'])
    a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
    if bb==0 or a==bb: continue
    X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0]); y=(a-1,0)
    rest=[(c,0) for c in range(a-2,-1,-1)]
    LA,_=peel(b_,X+[y]+rest); xA=set(LA[:bb])
    Tt={**{p:2 for p in LA[:bb]},**{p:1 for p in LA[bb:]}}
    wc=word_cells(Tt); pos={p:n for n,p in enumerate(wc)}
    ones=[p for p in wc if Tt[p]==1]; mp=match_partner(Tt); ui,_=unmatched(Tt,1)
    q={}
    for i in range(bb+1):
        o=X[:i]+[y]+X[i:]+rest; L,_=peel(b_,o); G=set(L[:bb+1])
        st['W1 n']+=1; ok=xA<G and len(G-xA)==1
        st['W1']+=ok
        if ok: q[i]=(G-xA).pop()
    if len(q)==bb+1:
        st['W2']+= q[bb]==ones[-1]
        st['G0 = rightmost unmatched']+= q[0]==ui[-1]
        for i in range(1,bb+1):
            st['W3 n']+=1; st['W3 weakly left']+= pos[q[i-1]]<=pos[q[i]]
            st['W4 moved iff q_i matched']+= (q[i-1]!=q[i])==(q[i] in mp)
            if q[i-1]!=q[i]:
                st['moves']+=1
                # does it skip exactly to the previous 1 that is ... ?
                st['move to next 1 to the left']+= ones.index(q[i-1])==ones.index(q[i])-1
                st['moved q_i partner is x_i landing']+= q[i] in mp and mp[q[i]]==LA[i-1]
    if len(ex)<5 and bb>=2: ex.append((lam,mu,nt,[pos[q[i]] for i in q],[pos[p] for p in ones],{pos[k]:pos[v] for k,v in mp.items()},[pos[p] for p in LA[:bb]]))
print(dict(st))
for e in ex: print(e)
