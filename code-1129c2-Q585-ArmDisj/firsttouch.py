"""Step 2 mechanism check: for every unit triangle t in a region of a B-step >= f+1 (resp. C-step >= f+1), the tile removed
at the first such step and covering t equals the tile of tau_f (board before step f) covering t.  Also Step 1: t not in Delta.
usage: firsttouch.py S0 S1"""
import sys
sys.argv = [sys.argv[0], sys.argv[1], sys.argv[2]]
src = open('/home/clio/projects/proofs/code-1128c2-Q585-SW/gcheck.py').read().split("st = Counter(); S0, S1")[0]
exec(src)
SNAP = []
_s7 = migrate.Board.step
def sstep(self, R, d):
    if RON[0]: SNAP.append({t: v for t, v in self.tiles.items()})
    R2 = _s7(self, R, d)
    if R2 is None and RON[0]: SNAP.pop()
    return R2
migrate.Board.step = sstep
def run(b, ij, dv):
    SNAP.clear(); REG.clear(); RON[0] = True; t = b.nest[0]['pos'].pop(ij); b.journey(t, 0, unit_dir(dv)); RON[0] = False
    return list(SNAP), list(REG)
def cover(tiles):
    out = {}
    for t, (kind, vs) in tiles.items():
        if kind == 'rh': continue
        for tri in units([(kind, vs)]): out[tri] = vs
    return out
st = Counter(); S0, S1 = int(sys.argv[1]), int(sys.argv[2])
def dv(g): return (g[2][0]-g[0][0], g[2][1]-g[0][1])
for k, (key, b0) in enumerate(census()):
    if k < S0 or k >= S1: continue
    for b, dirs in closure(b0):
        for x in corners(set(b.nest[0]['pos'])):
            SB, RB = run(copy.deepcopy(b), x, dirs['B']); SC, RC = run(copy.deepcopy(b), x, dirs['C'])
            if not RB: continue
            d0 = dv(RB[0][1])
            f = next((i for i in range(len(RB)) if i+1 < len(RB) and dv(RB[i+1][1]) not in (d0, (-d0[0], -d0[1]))), None)
            if f is None: continue
            covf = cover(SB[f]); st[('tau_f same for B and C', cover(SC[f]) == covf)] += 1
            Delta = RB[f][0]
            for T, S_, R_ in (('B', SB, RB), ('C', SC, RC)):
                seen = set()
                for j in range(f+1, len(R_)):
                    cj = cover(S_[j])
                    for t in R_[j][0]:
                        if t in seen: continue
                        seen.add(t)
                        st[(T, 'Step1 t not in Delta', t not in Delta)] += 1
                        st[(T, 'Step2 first-touch tile = tau_f tile', cj.get(t) == covf.get(t))] += 1
for kk in sorted(st, key=str): print(st[kk], kk)
