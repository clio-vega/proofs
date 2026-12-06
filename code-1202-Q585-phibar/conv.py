"""Which reading-word convention makes SB = d_2(SA)? Also print failures with cell coordinates."""
import sys, copy
sys.path.insert(0,'.')
exec(open('std.py').read().split("st=Counter()")[0])
convs={
 'rows r desc, c asc':lambda S:sorted(S,key=lambda x:(-x[1],x[0])),
 'rows r desc, c desc':lambda S:sorted(S,key=lambda x:(-x[1],-x[0])),
 'rows r asc, c asc':lambda S:sorted(S,key=lambda x:(x[1],x[0])),
 'rows r asc, c desc':lambda S:sorted(S,key=lambda x:(x[1],-x[0])),
 'cols c asc, r desc':lambda S:sorted(S,key=lambda x:(x[0],-x[1])),
 'cols c asc, r asc':lambda S:sorted(S,key=lambda x:(x[0],x[1])),
 'cols c desc, r desc':lambda S:sorted(S,key=lambda x:(-x[0],-x[1])),
 'cols c desc, r asc':lambda S:sorted(S,key=lambda x:(-x[0],x[1])),
}
def dd(S,i,order):
    w=[S[c] for c in order(S)]; pos={v:k for k,v in enumerate(w)}
    inv={v:x for x,v in S.items()}; S2=dict(S)
    def swap(u,v): S2[inv[u]]=v; S2[inv[v]]=u
    a,b,c=i-1,i,i+1; pa,pb,pc=pos[a],pos[b],pos[c]
    if min(pb,pc)<pa<max(pb,pc): swap(b,c)
    elif min(pa,pb)<pc<max(pa,pb): swap(a,b)
    return S2
st=Counter(); fails=[]
N=int(sys.argv[1])
for lam,mu,nt,T,c in census(N,1):
    if len(lam)!=2: continue
    b0=mosaic_of(T,nt); A=sorted(b0.nest[0]['pos'])
    a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
    if bb==0 or a==bb: continue
    X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0]); y=(a-1,0)
    for i in range(1,bb+1):
        Mi=copy.deepcopy(b0)
        for x in X[:i-1]: send(Mi,x)
        Xi=X[i-1:]; rest=[(c_,0) for c_ in range(a-2,-1,-1)]
        SA=std_tab(Mi,[Xi[0],y]+Xi[1:]+rest); SB=std_tab(Mi,[y,Xi[0]]+Xi[1:]+rest)
        con=[k for k,v in SB.items() if v==1]==[k for k,v in SA.items() if v==1]
        st['n']+=1
        for nm,o in convs.items(): st[nm]+= SB==dd(SA,2,o)
        if SB!=dd(SA,2,convs['rows r desc, c asc']):
            inv={v:k for k,v in SA.items()}; invB={v:k for k,v in SB.items()}
            fails.append((con,lam,mu,A,i,[inv[v] for v in sorted(inv)],[invB[v] for v in sorted(invB)]))
for k in st: print(k,st[k])
for f in fails[:8]: print('contested' if f[0] else 'uncont', 'lam',f[1],'mu',f[2],'lvl',f[4],'\n   A cells by index',f[5],'\n   B cells by index',f[6])
