"""Hole path of one jdt slide on a 0-filled skew tableau; r_j census + lesion search.
Model matches TworowD4Kernel/Q602PrefixLemma.lean: cells 1-indexed, entry s = A(p s)."""
import itertools, random
INF = 10**9

def is_ss(nu, mu, ent):
    """ent: dict (r,c)->val on cells of nu, 0 exactly on mu. rows weakly inc,
    cols strictly inc among POSITIVE values."""
    for (r,c),v in ent.items():
        if ((r,c) in mu) != (v==0): return False
    for (r,c),v in ent.items():
        if (r,c+1) in ent and not v <= ent[(r,c+1)]: return False
        if (r+1,c) in ent and v>0 and ent[(r+1,c)]>0 and not v < ent[(r+1,c)]: return False
    return True

def cells(sh): return {(r+1,c+1) for r,x in enumerate(sh) for c in range(x)}

def hole_path(ent, p0):
    """slide rule: D=A(r+1,c), R=A(r,c+1), +inf outside; down iff D<=R."""
    p=[p0]
    while True:
        r,c=p[-1]
        D=ent.get((r+1,c),INF); R=ent.get((r,c+1),INF)
        if D==INF and R==INF: break
        p.append((r+1,c) if D<=R else (r,c+1))
    return p

def lastTrue(f,n):
    k=0
    for s in range(n+1):
        if f(s): k=s
    return k

def stats(ent,p0,jmax):
    p=hole_path(ent,p0); L=len(p)-1
    e=[ent[x] for x in p]
    sI=[lastTrue(lambda s: e[s]<=j, L) for j in range(jmax+1)]
    r=[p[s][0] for s in sI]
    return p,e,L,sI,r

# ---- a genuine semistandard instance, enumerated (not invented) ----
found=[]
nu_sh=[3,3,2]; mu_sh=[2,1,0]
nu=cells(nu_sh); mu=cells(mu_sh)
skew=sorted(nu-mu)
for vals in itertools.product(range(1,4),repeat=len(skew)):
    ent={x:0 for x in mu}; ent.update(dict(zip(skew,vals)))
    if not is_ss(nu,mu,ent): continue
    # inside corners of mu: (k, mu_k) with mu_{k+1} < mu_k
    for k in range(1,len(mu_sh)+1):
        mk=mu_sh[k-1]; mk1=mu_sh[k] if k<len(mu_sh) else 0
        if mk>0 and mk1<mk:
            p,e,L,sI,r=stats(ent,(k,mk),4)
            inc=[r[j+1]-r[j] for j in range(4)]
            found.append((sum(1 for d in inc if d==1),ent,(k,mk),p,e,L,sI,r,inc))
found.sort(key=lambda t:-t[0])
print("=== genuine semistandard instances: %d; most r-movement first ===" % len(found))
for t in found[:3]:
    _,ent,p0,p,e,L,sI,r,inc = t
    print(" p0=%s  path=%s" % (p0,p))
    print("   entry=%s  L=%d  s(j)=%s  r_j=%s  inc=%s  mono=%s  inc<=1=%s"
          % (e,L,sI,r,inc,all(d>=0 for d in inc),all(d<=1 for d in inc)))

# ---- census: do the two theorems ever come close to failing? ----
tot=mono=incok=movers=0
for sh_nu in ([3,3,2],[4,3,2],[3,2,2],[4,4,3]):
  for sh_mu in ([2,1,0],[2,2,0],[1,1,0],[3,2,1],[2,1,1]):
    if any(a>b for a,b in zip(sh_mu,sh_nu)) or sh_mu!=sorted(sh_mu,reverse=True): continue
    nu=cells(sh_nu); mu=cells(sh_mu); skew=sorted(nu-mu)
    if not skew or not mu: continue
    rnd=random.Random(17)
    for _ in range(3000):
        vals=[rnd.randrange(1,5) for _ in skew]
        ent={x:0 for x in mu}; ent.update(dict(zip(skew,vals)))
        if not is_ss(nu,mu,ent): continue
        for k in range(1,len(sh_mu)+1):
            mk=sh_mu[k-1]; mk1=sh_mu[k] if k<len(sh_mu) else 0
            if mk==0 or mk1>=mk: continue
            p,e,L,sI,r=stats(ent,(k,mk),6)
            inc=[r[j+1]-r[j] for j in range(6)]
            tot+=1
            mono+= all(d>=0 for d in inc)
            incok+= all(d<=1 for d in inc)
            movers+= any(d==1 for d in inc)
print("\n=== census over semistandard instances ===")
print("instances=%d  r_j monotone: %d/%d   r_{j+1}<=r_j+1: %d/%d   r actually moves: %d/%d"
      % (tot,mono,tot,incok,tot,movers,tot))

# ---- lesion: drop column strictness; search for maximal divergence of Step 2 ----
print("\n=== lesion: column strictness dropped, searched for max divergence ===")
best=None
for L in range(1,5):
  for steps in itertools.product([0,1],repeat=L):      # 0=down 1=right
    p=[(1,1)]
    for d in steps:
        r,c=p[-1]; p.append((r,c+1) if d else (r+1,c))
    for e in itertools.product(range(0,3),repeat=L):
        e=(0,)+e
        if any(e[s+1]<e[s] for s in range(L)): continue      # keep entries weakly inc
        ss = all((e[s]<e[s+1]) if steps[s]==0 else (e[s]<=e[s+1]) for s in range(L))
        sI=[lastTrue(lambda s: e[s]<=j, L) for j in range(3)]
        r=[p[s][0] for s in sI]
        div=max(r[j+1]-r[j] for j in range(2))
        mono=all(r[j+1]-r[j]>=0 for j in range(2))
        if not ss and (best is None or div>best[0]):
            best=(div,L,steps,e,sI,r,mono,ss)
div,L,steps,e,sI,r,mono,ss=best
print(" max Step-2 divergence over NON-semistandard instances: r_{j+1}-r_j = %d (bound is 1)" % div)
print(" witness: L=%d steps=%s (0=down) path=%s entry=%s" % (L,steps,p if False else None,e))
pw=[(1,1)]
for d in steps:
    rr,cc=pw[-1]; pw.append((rr,cc+1) if d else (rr+1,cc))
print("   path=%s  s(j)=%s  r_j=%s" % (pw,sI,r))
print("   Semistandard holds? %s   hmono (r_j monotone) holds? %s  <-- lesion VOID for hmono" % (ss,mono))
