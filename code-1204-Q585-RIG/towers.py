"""For mosaics with alpha=empty: column lengths r_l (u0-ribbons, per level of T_d) and s_j (u150-ribbons, per level of T_m)."""
import sys
sys.path.insert(0, '/home/clio/projects/code-1005c3-mosaic')
import mosaic as M
from collections import defaultdict
from census import comp
U = M.DIR
def par_dirs(t):
    X = M.sub(t[1],t[0]); Y = M.sub(t[3],t[0])
    return {M.DIR2ANG[X] % 180, M.DIR2ANG[Y] % 180}
def analyse(T, d, m):
    cnt0 = defaultdict(int); cnt1 = defaultdict(int); types=defaultdict(int)
    for t in T:
        if len(t)==3: continue
        D = frozenset(par_dirs(t)); types[tuple(sorted(D))]+=1
        if 0 in D:
            # p0 edge: min vertex's (a,b)
            v = min(t, key=lambda z:(z[0],z[1]))
            cnt0[(v[0],v[1])] += 1   # level = b
        if 150 in D:
            v = min(t, key=lambda z:(z[3],-z[2]))
            cnt1[(v[2],v[3])] += 1
    lev0 = defaultdict(set)
    for (a,b),c in cnt0.items(): lev0[b].add(c)
    return dict(types), dict(lev0), dict(cnt1)
if __name__=='__main__':
    n,d = int(sys.argv[1]), int(sys.argv[2]); m=n-d
    import itertools
    def parts(d,m):
        if d==0: yield (); return
        for k in range(m,-1,-1):
            for p in parts(d-1,k): yield (k,)+p
    for beta in parts(d,m):
        beta=tuple(x for x in beta if x)
        g=comp(beta,d,m)
        T=M.mosaics_with_boundary(n,d,(),beta,g,limit=3)
        print(beta,g,len(T), analyse(T[0],d,m) if T else None)
