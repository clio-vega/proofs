"""Out-of-sample verification of the (Arm-disj) proof, size 6 (census_sized, residue RES mod 24) or size 5 (S0 S1).
 V1 lift-mono per step (s0, s1; B lower, C upper) on every journey of every nest-A corner;
 V2 V~ bounds: B-arm (steps >= f+1) gone-tile vertices >= s(V~), C-journey steps >= f+1 gone tiles <= s(V~), where V~ is
    the corner of R^B_{f+1} over V and also checked to be a corner of R^C_{f+1};
 V3 Arm-disj strong (C from f+1) and c1 form (C from f+2), plane unit triangles;
 L1 lesion: B-arm of x vs C-from-f'+1 of another corner x' of the same board.
usage: verify.py 6 RES   |  verify.py S0 S1"""
import sys
ARGS = sys.argv[1:]
sys.argv = [sys.argv[0], '0', '1']
exec(open('/home/clio/projects/proofs/code-1129c2-Q585-ArmDisj/liftmono.py').read().split("S0, S1 = int")[0])
st = Counter()
def dv(g): return (g[2][0]-g[0][0], g[2][1]-g[0][1])
s0 = lambda P: P[0]+P[1]; s1 = lambda P: P[3]
def boards():
    if ARGS[0] == '6':
        RES = int(ARGS[1])
        for k, (key, b0) in enumerate(census_sized()):
            if k % 24 != RES: continue
            try: cl = list(closure(b0))
            except RuntimeError: st['closure exploded'] += 1; continue
            yield from cl
    else:
        for k, (key, b0) in enumerate(census()):
            if int(ARGS[0]) <= k < int(ARGS[1]): yield from closure(b0)
def P2(P): return (P[0]+P[2], P[1]+P[3])
for b, dirs in boards():
    st['boards'] += 1
    S = set(b.nest[0]['pos']); data = {}
    for x in corners(S):
        LB, RB = ljour(copy.deepcopy(b), x, dirs['B']); LC, RC = ljour(copy.deepcopy(b), x, dirs['C'])
        st['corners'] += 1
        for T, L in (('B', LB), ('C', LC)):
            for (Ro, Rn, gone) in L:
                for lam in (s0, s1):
                    vo = [lam(P) for P in Ro]; vn = [lam(P) for P in Rn]; vs = [lam(P) for g in gone for P in g]
                    ok = (min(vn) >= min(vo) and min(vs) >= min(vo)) if T == 'B' else (max(vn) <= max(vo) and max(vs) <= max(vo))
                    st[('V1 lift-mono step', T, ok)] += 1
        if not RB: continue
        d0 = dv(RB[0][1])
        f = next((i for i in range(len(RB)) if i+1 < len(RB) and dv(RB[i+1][1]) not in (d0, (-d0[0], -d0[1]))), None)
        if f is None: st['no type-b step / no B step f+1'] += 1; continue
        M = RB[f][1][1]; V = (M[0]+2, M[1]-1)
        Vt = [P for P in LB[f][1] if P2(P) == V]
        st[('V~ unique corner of R^B over V', len(Vt) == 1)] += 1
        Vt = Vt[0]
        armB_t = [g for i in range(f+1, len(LB)) for g in LB[i][2] if len(g) > 0]
        armB = set().union(*[r[0] for r in RB[f+1:]])
        if len(LC) > f:
            st[('V~ is a corner of R^C_{f+1}', Vt in [tuple(P) for P in LC[f][1]] or tuple(Vt) in [tuple(P) for P in LC[f][1]])] += 1
        armC_t = [g for i in range(f+1, len(LC)) for g in LC[i][2]]
        armC1 = set().union(*[r[0] for r in RC[f+1:]]) if len(RC) > f+1 else set()
        armC2 = set().union(*[r[0] for r in RC[f+2:]]) if len(RC) > f+2 else set()
        okB = all(min(lam(P) for P in g) >= lam(Vt) for g in armB_t for lam in (s0, s1))
        okC = all(max(lam(P) for P in g) <= lam(Vt) for g in armC_t for lam in (s0, s1))
        st[('V2 B-arm tiles >= s(V~)', okB)] += 1; st[('V2 C-from-f+1 tiles <= s(V~)', okC)] += 1
        st[('V3 strong Arm-disj (C from f+1)', not (armB & armC1))] += 1
        st[('V3 c1-form Arm-disj (C from f+2)', not (armB & armC2))] += 1
        data[x] = (armB, armC1, armB_t, armC_t, Vt)
    xs = list(data)
    for x in xs:
        for x2 in xs:
            if x2 == x: continue
            armB, _, armB_t, _, Vt = data[x]; _, armC1, _, armC_t, Vt2 = data[x2]
            if not armB or not armC1: continue
            inter = bool(armB & armC1)
            bound = all(min(lam(P) for P in g) >= max(lam(Q) for h in armC_t for Q in h) for g in armB_t for lam in (s0, s1)) if armC_t else True
            st[('L1 cross-corner pair: intersect', inter)] += 1
            if inter: st[('L1 intersecting pair separated by the s-bounds (must be False)', bound)] += 1
for kk in sorted(st, key=str): print(st[kk], kk)
