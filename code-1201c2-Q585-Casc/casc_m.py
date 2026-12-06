import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1201-Q585-L')
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0,'/home/clio/projects/proofs/code-1130c2-Q585-ACM')
from common import *
from crys import word_cells
from wake import send
from solo import boxes
from collections import Counter
def unmatched(T, ignore=()):
    stack=0; un=[]
    for c in word_cells(T):
        if T[c]==2:
            if c not in ignore: stack+=1
        else:
            if stack: stack-=1
            else: un.append(c)
    return un
def run(M, order):
    b=copy.deepcopy(M); Rs=[send(b,r) for r in order]; return boxes(b,Rs)
def solo(M, r): return run(M,[r])[0]
st=Counter(); lens=Counter(); EX=[]
N=int(sys.argv[1]); mn=int(sys.argv[2]) if len(sys.argv)>2 else 1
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
        L,_=peel(Mi,Xi+[y]+rest)
        Tb={**{p:2 for p in L[:len(Xi)]},**{p:1 for p in L[len(Xi):]}}
        tx=L[0]; U0=unmatched(Tb); U1=unmatched(Tb,{tx}); q0=U0[-1]; q1=U1[-1]
        ty=solo(Mi,y)
        LA=run(Mi,[Xi[0],y]+Xi[1:]); LB=run(Mi,[y,Xi[0]]+Xi[1:])
        l1={k:LA[0] if k==0 else LA[k+1] for k in range(len(Xi))}; yA=LA[1]
        l0={k:LB[k+1] for k in range(len(Xi))}; yB=LB[0]
        moved={k for k in l1 if l1[k]!=l0[k]}
        contested = ty==tx
        if not contested:
            st['nc']+=1; st['CTRL nc: no top moves']+= not moved; continue
        st['c']+=1
        st['repl: x lands on q0']+= l0[0]==q0
        st['sw: G0==x_A-tx+q0']+= set(l0.values())==(set(l1.values())-{tx})|{q0}
        inv={v:k for k,v in l1.items()}
        chain=[0]; seen={0}; ok=True
        while l0[chain[-1]] in inv:
            k=inv[l0[chain[-1]]]
            if k in seen: ok=False; break
            chain.append(k); seen.add(k)
        lens[len(chain)]+=1
        wcp={cc:t for t,cc in enumerate(word_cells(Tb))}
        m=sum(1 for d in l1.values() if d!=tx and wcp[d]>wcp[q0])
        st['F chain length == 1+m (m = 2-cells of x_A-tx after q0)']+= len(chain)==1+m
        st['C1 moved == chain']+= ok and moved==set(chain)
        st['C2 endpoint==q0']+= l0[chain[-1]]==q0
        st['C3 increasing send order']+= all(chain[t]<chain[t+1] for t in range(len(chain)-1))
        wc=word_cells(Tb); pos={cc:t for t,cc in enumerate(wc)}
        bxs=[l1[0]]+[l0[k] for k in chain]
        dirs=[pos[bxs[t+1]]-pos[bxs[t]] for t in range(len(bxs)-1)]
        st['C4 monotone reading order']+= all(d>0 for d in dirs) or all(d<0 for d in dirs)
        st['C4+ reading order increasing']+= all(d>0 for d in dirs)
        if False:
         pass
        # C5: link j->k is a contest at board B_j (order B, before top j sent)
        c5=True
        for t in range(len(chain)-1):
            j,k=chain[t],chain[t+1]
            Bj=copy.deepcopy(Mi); send(Bj,y)
            for kk in range(j): send(Bj,Xi[kk])
            try: sj=solo(Bj,Xi[j]); sk=solo(Bj,Xi[k])
            except RuntimeError: c5=None; break
            if not (sj==sk==l1[k]): c5=False
        st['C5 each link a contest']+= c5 is True; st['C5 ill-posed (x_k not a corner)']+= c5 is None
        st['lesion informative (U0 has >=2)']+= len(U0)>=2
        st['LESION endpoint==leftmost unmatched']+= l0[chain[-1]]==U0[0]
        st['yA==q1']+= yA==q1; st['yB==tx']+= yB==tx
        if len(EX)<6 and len(chain)>1: EX.append((lam,mu,nt,i,[(Xi[k],l1[k],l0[k]) for k in chain],q0,q1,tx,dict(Tb)))
print(dict(st)); print('chain lengths',dict(lens))
for e in EX: print(e)
