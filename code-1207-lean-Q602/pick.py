import itertools
# 0-filled skew tableau as list of rows (lists of ints), 0 = inner cell
def rowlens(T, jmax):
    return [[sum(1 for e in row if e <= j) for row in T] for j in range(jmax+1)]
def alpha(T, j, r):  # 1-indexed row r
    if r-1 < len(T): return sum(1 for e in T[r-1] if e <= j)
    return 0
def W(T, i, j): return alpha(T,j,i) - alpha(T,j+1,i+1)
def path(T, k):
    # inside corner p0=(k,m), m = mu_k = alpha(T,0,k)
    m = alpha(T,0,k)
    cells=[(k,m)]
    r,c=k,m
    def ent(r,c):
        if r-1<len(T) and c-1<len(T[r-1]) and c>=1: return T[r-1][c-1]
        return None
    while True:
        D=ent(r+1,c); R=ent(r,c+1)
        if D is None and R is None: break
        if R is None or (D is not None and D<=R): r=r+1
        else: c=c+1
        cells.append((r,c))
    return cells
def rseq(T,k,jmax):
    P=path(T,k); out=[]
    for j in range(jmax+1):
        s=max(s for s,(r,c) in enumerate(P) if alpha(T,j,r)>=c and r<=len(T) and c<=alpha(T,j,r))
        out.append(P[s][0])
    return out
# candidate: mu=(2,1), nu=(3,3,2)
cands=[
 [[0,0,1],[0,1,2],[2,3]],
 [[0,0,1],[0,2,2],[1,3]],
 [[0,0,1],[0,1,1],[2,2]],
 [[0,0,2],[0,1,3],[2,4]],
 [[0,0,1],[0,2,3],[1,2]],
]
for T in cands:
    k=2  # inside corner row 2: mu_2=1, mu_3=0<1 ok
    P=path(T,k); R=rseq(T,k,5)
    inc=[j for j in range(5) if W(T,R[j],j)==0]
    print(T, "path",P, "r",R, "W(r_j,j)=0 at j=",inc, "mu=",[alpha(T,0,r) for r in (1,2,3)])

print("=== search ===")
best=None
def ssyt(nu,mu,maxe):
    # generate 0-filled semistandard skew tableaux
    cells=[(r,c) for r in range(1,len(nu)+1) for c in range(1,nu[r-1]+1)]
    def ok(T):
        for r in range(1,len(nu)+1):
            row=[T[(r,c)] for c in range(1,nu[r-1]+1)]
            if any(row[i]>row[i+1] for i in range(len(row)-1)): return False
        for (r,c) in cells:
            if (r+1,c) in T and T[(r,c)]>0 and T[(r+1,c)]>0 and T[(r,c)]>=T[(r+1,c)]: return False
            if (r+1,c) in T and T[(r,c)]==0 and T[(r+1,c)]==0: pass
        return True
    free=[(r,c) for (r,c) in cells if not (r<=len(mu) and c<=mu[r-1])]
    for vals in itertools.product(range(1,maxe+1),repeat=len(free)):
        T={}
        for (r,c) in cells: T[(r,c)]=0
        for (rc,v) in zip(free,vals): T[rc]=v
        if ok(T):
            yield [[T[(r,c)] for c in range(1,nu[r-1]+1)] for r in range(1,len(nu)+1)]
for nu,mu in [((3,3,2),(2,1)),((3,2,2),(2,1)),((4,3,1),(2,2)),((3,3,3),(2,2))]:
    for T in ssyt(nu,mu,4):
        for k in range(1,len(mu)+1):
            if mu[k-1]==0: continue
            if k<len(mu) and mu[k]>=mu[k-1]: continue
            R=rseq(T,k,5)
            inc=[j for j in range(5) if W(T,R[j],j)==0]
            if best is None or len(inc)>len(best[2]):
                best=(T,k,inc,R,nu,mu)
print("best:",best)
