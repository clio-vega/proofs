import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0,'/home/clio/projects/proofs/code-1130c2-Q585-ACM')
from common import *
from wake import send
from collections import Counter
def ss(T,rowkey):   # rowkey: 'r' => rows fixed r (weak in c), cols fixed c (strict in r); 'c' => transposed
    for (c,r),v in T.items():
        if rowkey=='r':
            if (c+1,r) in T and T[(c+1,r)]<v: return False
            if (c,r+1) in T and T[(c,r+1)]<=v: return False
        else:
            if (c,r+1) in T and T[(c,r+1)]<v: return False
            if (c+1,r) in T and T[(c+1,r)]<=v: return False
    return True
st=Counter()
for lam,mu,nt,T0,c in census(int(sys.argv[1]),1):
    if len(lam)!=2: continue
    b0=mosaic_of(T0,nt); A=sorted(b0.nest[0]['pos'])
    a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
    if bb==0 or a==bb: continue
    X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0]); y=(a-1,0); rest=[(c_,0) for c_ in range(a-2,-1,-1)]
    L,_=peel(copy.deepcopy(b0),X+[y]+rest); T={p:(2 if k<len(X) else 1) for k,p in enumerate(L)}
    st['n']+=1; st['ss rows=r']+=ss(T,'r'); st['ss rows=c']+=ss(T,'c')
    # adjacency stats
    st['horiz adj pairs (c+1,r)']+=sum((c+1,r) in T for c,r in T); st['vert adj pairs (c,r+1)']+=sum((c,r+1) in T for c,r in T)
print(dict(st))
