"""PROVE 12-02 c2: (RIG) on M^g (C empty), B-landing of each A cell is order/time independent; identify psi."""
import sys, copy, random
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0,'/home/clio/projects/proofs/code-1130c2-Q585-ACM')
from common import *
from wake import send, tiling
from helpers import corners
from tc import readout_board, sendB
from collections import Counter, defaultdict
random.seed(1)
st=Counter(); N=int(sys.argv[1]); mn=int(sys.argv[2]) if len(sys.argv)>2 else 1; R=int(sys.argv[3]) if len(sys.argv)>3 else 30
psis=Counter()
for lam,mu,nt,T0,cc in census(N,mn):
    if len(lam)!=2: continue
    b0=mosaic_of(T0,nt); A=sorted(b0.nest[0]['pos'])
    a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
    if bb==0 or a==bb: continue
    Mg,g,_=readout_board(b0)
    st['boards']+=1; st['C empty in M^g']+= len(Mg.nest[2]['pos'])==0
    land=defaultdict(set)
    for r in range(R):
        M=copy.deepcopy(Mg); S=set(M.nest[0]['pos'])
        while S:
            e=random.choice(corners(S)); X,ij=sendB(M,e); S.discard(e)
            st['dst is B']+= X==1; land[e].add(ij)
    st['cells']+=len(land); st['RIG constant']+=sum(1 for v in land.values() if len(v)==1)
    if all(len(v)==1 for v in land.values()):
        f={e:next(iter(v)) for e,v in land.items()}
        tr={(f[e][0]-e[0],f[e][1]-e[1]) for e in f}; sm={(f[e][0]+e[0],f[e][1]+e[1]) for e in f}
        trT={(f[e][0]-e[1],f[e][1]-e[0]) for e in f}; smT={(f[e][0]+e[1],f[e][1]+e[0]) for e in f}
        st['psi translation']+=len(tr)==1; st['psi point reflection K-e']+=len(sm)==1
        st['psi transpose+translation']+=len(trT)==1; st['psi transpose reflection']+=len(smT)==1
        if len(sm)==1: psis[(tuple(sorted(Counter(j for i,j in Mg.nest[0]['pos']).items())), next(iter(sm)))]+=1
for k in sorted(st): print(k,st[k])
print(list(psis.items())[:8])
