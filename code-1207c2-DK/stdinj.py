"""J1/TC's last unregistered ingredient: std is injective on semistandard tableaux of fixed
content.  PROOF: std orders cells by (value, column) and labels them 1..n, so it is weakly
increasing in the value; hence with content c=(c_1,...,c_m) the cells of value k are exactly
those whose label lies in (c_1+...+c_{k-1}, c_1+...+c_k].  So T is recovered from (std T, c)
-- that recovery IS eng.destd.  Check destd(std T, content T) == T exhaustively."""
import sys, itertools
sys.path.insert(0,'/home/clio/projects/proofs/code-1207-Q602b')
from eng import semistd, std, destd, content_of
def parts(n,r):
    if r==0: return [()] if n==0 else []
    out=[]
    for a in range(n,0,-1):
        for rest in parts(n-a,r-1):
            if not rest or rest[0]<=a: out.append((a,)+rest)
    return out
n=0; ok=0; collide=0; seen={}
for so in range(1,8):
    for th in parts(so,4):
        cells=[(i,j) for j,L in enumerate(th) for i in range(L)]
        for si in range(0,so):
            for nu in ([()] if si==0 else parts(si,4)):
                nus={(i,j) for j,L in enumerate(nu) for i in range(L)}
                if not nus<=set(cells): continue
                sk=[c for c in cells if c not in nus]
                if not sk or len(sk)>6: continue
                for vals in itertools.product(range(1,5),repeat=len(sk)):
                    T=dict(zip(sk,vals))
                    if not semistd(T): continue
                    n+=1; c=tuple(content_of(T))
                    ok += (destd(std(T),c)==T)
                    key=(tuple(sorted(std(T).items())),c)
                    if key in seen and seen[key]!=T: collide+=1
                    seen[key]=T
print("semistandard skew tableaux:",n)
print("  destd(std T, content T) == T :",ok,"/",n)
print("  distinct T sharing (std T, content) :",collide)
