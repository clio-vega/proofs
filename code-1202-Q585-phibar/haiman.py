"""PROVE 12-02 c1. Haiman transport test.
Nest SYT: value = n+1 - send index (first sent = largest).  Landing SYT on S: same values.
Claim H (Haiman, dual equivalence commutes with jdt): if migration = jdt switching, then for ANY chain of elementary dual
equivalences D with D(P_A)=P_B on the nest (straight shape, so a chain exists), D(S_A)=S_B.
Step 1: find the frame on S in which all landing tableaux are standard (8 conventions)."""
import sys, copy
sys.path.insert(0,'.')
exec(open('std.py').read().split("st=Counter()")[0])
from collections import deque
CONV={}
for rs in (1,-1):
  for cs in (1,-1):
    for sw in (0,1):
      CONV[(rs,cs,sw)]=(rs,cs,sw)
def frame(cell,cv):
    rs,cs,sw=cv; c,r=cell
    R,C=(rs*r, cs*c) if not sw else (rs*c, cs*r)
    return R,C           # English: R = row index (down), C = column (right)
def is_std(P,cv):
    F={frame(x,cv):v for x,v in P.items()}
    for (R,C),v in F.items():
        if (R,C+1) in F and F[(R,C+1)]<=v: return False
        if (R+1,C) in F and F[(R+1,C)]<=v: return False
    return True
def rword(P,cv):
    F={frame(x,cv):v for x,v in P.items()}
    cells=sorted(F,key=lambda t:(-t[0],t[1]))       # English row reading: bottom row first, left to right
    return [F[t] for t in cells]
def d(P,i,cv):
    w=rword(P,cv); pos={v:k for k,v in enumerate(w)}
    inv={v:x for x,v in P.items()}; P2=dict(P)
    def swap(u,v): P2[inv[u]]=v; P2[inv[v]]=u
    a,b,c=i-1,i,i+1; pa,pb,pc=pos[a],pos[b],pos[c]
    if min(pb,pc)<pa<max(pb,pc): swap(b,c)
    elif min(pa,pb)<pc<max(pa,pb): swap(a,b)
    return P2
NEST_CV=(1,1,1)   # nest cell (i,j): column i, row j -> want R=j, C=i : frame gives (rs*c, cs*r) with sw=1 -> (i, j). fix below
def nest_frame_cv():
    return None
def nest_std(order):
    n=len(order); P={cell:n-k for k,cell in enumerate(order)}   # first sent -> n
    return P
def nest_d(P,i):
    # nest cells (i,j): row j (0 top), column i. reading: bottom row first, left to right
    cells=sorted(P,key=lambda t:(-t[1],t[0])); w=[P[t] for t in cells]
    pos={v:k for k,v in enumerate(w)}; inv={v:x for x,v in P.items()}; P2=dict(P)
    def swap(u,v): P2[inv[u]]=v; P2[inv[v]]=u
    a,b,c=i-1,i,i+1; pa,pb,pc=pos[a],pos[b],pos[c]
    if min(pb,pc)<pa<max(pb,pc): swap(b,c)
    elif min(pa,pb)<pc<max(pa,pb): swap(a,b)
    return P2
def chain(PA,PB,n):
    key=lambda P:tuple(sorted(P.items()))
    seen={key(PA):[]}; dq=deque([PA])
    while dq:
        P=dq.popleft()
        if key(P)==key(PB): return seen[key(P)]
        for i in range(2,n):
            Q=nest_d(P,i)
            if key(Q) not in seen: seen[key(Q)]=seen[key(P)]+[i]; dq.append(Q)
    return None
if __name__=='__main__':
    st=Counter(); N=int(sys.argv[1]); mn=int(sys.argv[2]) if len(sys.argv)>2 else 1
    for lam,mu,nt,T,c in census(N,mn):
        if len(lam)!=2: continue
        b0=mosaic_of(T,nt); A=sorted(b0.nest[0]['pos'])
        a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
        if bb==0 or a==bb: continue
        X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0]); y=(a-1,0)
        for lv in range(1,bb+1):
            Mi=copy.deepcopy(b0)
            for x in X[:lv-1]: send(Mi,x)
            Xi=X[lv-1:]; rest=[(c_,0) for c_ in range(a-2,-1,-1)]
            oA=[Xi[0],y]+Xi[1:]+rest; oB=[y,Xi[0]]+Xi[1:]+rest
            n=len(oA)
            SA={k:n+1-v for k,v in std_tab(Mi,oA).items()}; SB={k:n+1-v for k,v in std_tab(Mi,oB).items()}
            con=[k for k,v in SB.items() if v==n]==[k for k,v in SA.items() if v==n]
            t='c' if con else 'u'; st[t+' n']+=1
            # nest frame: remaining nest cells at this level; check nest SYT standard
            PA=nest_std(oA); PB=nest_std(oB)
            okn=all(not((i+1,j) in PA and PA[(i+1,j)]<=v) and not((i,j+1) in PA and PA[(i,j+1)]<=v) for (i,j),v in PA.items())
            st[t+' nest P_A standard (row j, col i)']+=okn
            cvs=[cv for cv in CONV if is_std(SA,cv) and is_std(SB,cv)]
            st[t+' #frames S std = %d'%len(cvs)]+=1
            ch=chain(PA,PB,n)
            if ch is None: st[t+' no nest chain']+=1; continue
            st[t+' chain len %d'%len(ch)]+=1
            for cv in cvs:
                Q=SA
                for i in ch: Q=d(Q,i,cv)
                st[t+' H holds frame %s'%(cv,)]+= Q==SB
                st[t+' tried frame %s'%(cv,)]+=1
    for k in sorted(st): print(k,st[k])
