"""Step 0: record (frame type of (E2,N2) on B, frame type of (E3,N3) on C, rectangle dims, dx) for the t2 population."""
import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1112c2-Q585'); sys.path.insert(0,'/home/clio/projects/proofs/code-1113-Q585-H1')
sys.path.insert(0,'/home/clio/projects/proofs/code-1114-Q585-G1')
from readouts import *
from compare import beta_cm, trim
from commutor import LR, parts
from collections import Counter
from transit import go
neg = lambda v: tuple(-a for a in v)
def ftype(nest, E, N):
    u, w = nest['u'], nest['w']
    for name, (a, b_) in {'+id': (u, w), '-id': (neg(u), neg(w)), '+sw': (w, u), '-sw': (neg(w), neg(u))}.items():
        if (a, b_) == (E, N): return name
    return '?'
st = Counter(); bad = []
for a in range(1, 6):
 for c_ in range(1, 6):
  for lam in parts(a, 4):
   for mu in parts(c_, 4):
    for nu, bs in LR(lam, mu, 4).items():
      if len(bs) < 2: continue
      nt = trim(nu)
      for bb in bs:
        T = beta_cm(bb, lam, mu, nt)
        k0, k1 = max(nt[0], 1)+1, len(nt)+1
        b0 = canonical(nt, k0, k1); B = b0.nest[1]
        migrate_flock(b0, 1, {B['pos'][(c, r)]: v for (c, r), v in T.items()}, B['u'], B['w'], 'E')
        b = copy.deepcopy(b0); d2, F2, (E2, N2), box2, _ = go(b, 1, 'N')
        start = {t: box_of(b, 1, b.tiles[t][1], E2, N2) for t in F2}
        order = sorted(F2, key=lambda t: (F2[t], start[t][0]))
        inv = {t: ij for ij, t in b.nest[1]['pos'].items()}
        d = unit_dir(neg(N2)); land = {}
        for t in order:
            del b.nest[1]['pos'][inv[t]]
            R, X, ij, s = b.journey(t, 1, d); land[t] = R
        E3, N3, _ = induced(b, 2, E2, N2)
        fin = {t: box_of(b, 2, b.tiles[land[t]][1], E3, N3) for t in order}
        dx = {(fin[t][0]-start[t][0], fin[t][1]-start[t][1]) for t in order}
        tB, tC = ftype(b.nest[1], E2, N2), ftype(b.nest[2], E3, N3)
        # predicted: K=(W-1,H-1); try both (k0,k1) assignments and report which matches
        s = 1 if tB[0] == '+' else -1; sw = tB[1:] == 'sw'
        preds = {}
        for nm, (W, H) in {'W=k0': (k0, k1), 'W=k1': (k1, k0)}.items():
            K = (W-1, H-1); sK = (K[1], K[0]) if sw else K
            preds[nm] = (-sK[0]-1, -sK[1]-1) if s == 1 else (sK[0]+1, sK[1]+1)
        st['n'] += 1; st[f'B {tB} -> C {tC}'] += 1; st['dx constant'] += len(dx) == 1
        for nm, p in preds.items(): st[f'pred {nm}'] += dx == {p}
print(dict(st))
