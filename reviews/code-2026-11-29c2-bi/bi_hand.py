"""Cold re-derivation of Prop branch-identity (proofs/2026-11-29-Q585-Hmono.tex, l.289-315),
written from the tex's stated rules only -- NO engine, NO brslot.py / the PROVE scripts.
Coordinates (a,b) = a + b*omega, omega = e^{i pi/3}; M = (0,0); D=(0,1), u1=(1,-1), u2=(1,0).
Initial zone content from the label rules in the proof; operations = (region, rotation) from
Thm br / Cor lb as written; rotation angle chosen as the one the text names, and CHECKED to
map the region onto itself and to realise the gash move the text states."""
import cmath, itertools
W = cmath.exp(1j*cmath.pi/3)
def z(p): return p[0] + p[1]*W
def unz(c):
    b = round(c.imag / W.imag); a = round(c.real - b*W.real)
    assert abs(z((a, b)) - c) < 1e-9; return (a, b)
add = lambda p, q: (p[0]+q[0], p[1]+q[1]); sub = lambda p, q: (p[0]-q[0], p[1]-q[1])
D, u1, u2 = (0, 1), (1, -1), (1, 0)
M = (0, 0); N = add(M, u1)
tri = lambda *v: frozenset(v)
T = dict(TL=tri(sub(M, D), M, N), TM=tri(M, N, add(M, u2)), TR=tri(M, add(M, u2), add(M, D)),
         Tap=tri(N, add(M, u2), add(N, u2)))
T['Lam'] = frozenset(sub(v, D) for v in T['TM']); T['TyL'] = frozenset(sub(v, D) for v in T['TL'])
T['S2'] = tri(sub(N, D), N, add(N, u1)); T['S3'] = tri(N, add(N, u1), add(N, u2))
T['S3p'] = tri(add(N, u1), add(N, u2), add(add(N, u1), u2)); T['S3mD'] = frozenset(sub(v, D) for v in T['S3'])
name = {v: k for k, v in T.items()}
def cls(e):  # direction class of a unit edge
    d = sub(*e); d = d if d in (D, u1, u2) else (-d[0], -d[1]); assert d in (D, u1, u2), e
    return {D: 'D', u1: 'u1', u2: 'u2'}[d]
def edges(t): return [frozenset(e) for e in itertools.combinations(sorted(t), 2)]
def rot_map(region, ang):
    c = sum(z(v) for t in region for v in T[t]) / (3*len(region))
    f = lambda p: unz(c + (z(p) - c)*cmath.exp(1j*ang))
    img = {t: name.get(frozenset(f(v) for v in T[t])) for t in region}
    assert set(img.values()) == set(region), ("region not invariant", region, ang, img)
    return f, img
def rot_cls(ang):  # how direction classes permute under rotation by ang
    f = lambda d: unz(z(d)*cmath.exp(1j*ang))
    return {k: cls((f(v), (0, 0))) for k, v in (('D', D), ('u1', u1), ('u2', u2))}
def apply(state, region, ang):
    f, img = rot_map(region, ang); pc = rot_cls(ang); new = dict(state)
    for t in region:
        cont = state[t]
        if cont[0] == 'sq':  # ('sq', id, {class: label})
            cont = ('sq', cont[1], {pc[k]: v for k, v in cont[2].items()})
        new[img[t]] = cont
    return new
def gash_move(region, ang, g_old, g_new):
    f, _ = rot_map(region, ang); return frozenset(map(f, g_old)) == frozenset(g_new)
deg = lambda d: d*cmath.pi/180
def check_labels(state, label):  # every shared edge of two zone triangles carries one label
    bad = []
    def lab(t, e):
        c = state[t]
        if c[0] == 'pure': return c[1]
        s = c[2]; k = cls(tuple(e))
        if k not in s: return 'diag'
        return s[k]
    for t1, t2 in itertools.combinations(state, 2):
        sh = set(T[t1]) & set(T[t2])
        if len(sh) == 2:
            e = frozenset(sh); l1, l2 = lab(t1, e), lab(t2, e)
            if l1 != l2 and not (l1 == l2 == 'diag'): bad.append((t1, t2, l1, l2))
    print(f"  [{label}] edge-label consistency: {'OK' if not bad else bad}")
    return not bad

ok_all = True
for case in ('S2', 'S3'):
  for alpha in (0, 1):
    b = 1 - alpha
    A = ('sq', 'A', {'u1': alpha, 'u2': b})          # A = {TM, Tap}; diag D
    st = dict(TL=('pure', alpha), TR=('pure', b), Lam=('pure', alpha), TyL=('pure', alpha), TM=A, Tap=A)
    if case == 'S2':
        Bq = ('sq', 'B', {'u1': b, 'D': alpha})     # B = {S2, S3-D}; diag u2
        st.update(S3=('pure', b), S2=Bq, S3mD=Bq)
    else:
        Cq = ('sq', 'C', {'u1': alpha, 'u2': b})    # C = {S3, S3'}; diag D
        st.update(S2=('pure', alpha), S3=Cq, S3p=Cq)
    print(f"case {case}, alpha={alpha}")
    ok_all &= check_labels(st, 'tau zone')
    Delta = ['TL', 'TM', 'TR', 'Tap']
    # rho: M-D -> M+D -> N+u2 -> M-D ; which angle realises it?
    for a_ in (-120, 120):
        f, _ = rot_map(Delta, deg(a_))
        if f(sub(M, D)) == add(M, D) and f(add(M, D)) == add(N, u2): rho = a_
    sig = -rho
    print(f"  rho = {rho:+d} deg (text: -120), sigma = {sig:+d} (text: +120)")
    ok_all &= (rho == -120)
    # LEFT: Delta_B (rho), y_f strip on Y_f+[0,1]u2, y_{f+1}
    yf_L = ['TyL', 'Lam', 'TL', 'TM']
    assert gash_move(yf_L, deg(180), [sub(M, add(D, D)), M], [sub(add(M, u2), add(D, D)), add(M, u2)])
    L = apply(apply(st, Delta, deg(rho)), yf_L, deg(180))
    if case == 'S2':
        reg = ['S3mD', 'S2', 'S3', 'Tap']; ang = 180
        assert gash_move(reg, deg(180), [sub(N, D), add(N, D)], [add(sub(N, D), u1), add(add(N, D), u1)])
    else:
        reg = ['S2', 'S3', 'Tap', 'S3p']
        tgt = [sub(N, D), add(add(N, u1), u2)]
        angs = [a_ for a_ in (-120, 120) if gash_move(reg, deg(a_), [sub(N, D), add(N, D)], tgt)]
        assert len(angs) == 1; ang = angs[0]
        print(f"  left y_(f+1) case S3 angle = {ang:+d} (text: +120)"); ok_all &= (ang == 120)
    L = apply(L, reg, deg(ang))
    # RIGHT: Delta_C (sigma), x_{f+1}, y_f on Delta-D (rho' = rho - D), y_{f+1} strip F_R
    R = apply(st, Delta, deg(sig))
    if case == 'S2':
        reg = ['Lam', 'S2', 'S3', 'S3mD']   # triangle M-D, N+u2, N-D+u1 ; M-D -> N+u2 -> N-D+u1
        angs = [a_ for a_ in (-120, 120) if rot_map(reg, deg(a_))[0](sub(M, D)) == add(N, u2)]
        assert len(angs) == 1; ang = angs[0]
        print(f"  right x_(f+1) case S2 angle = {ang:+d} (text: -120)"); ok_all &= (ang == -120)
        assert gash_move(reg, deg(ang), [sub(M, D), add(N, u2)], [add(sub(N, D), u1), add(N, u2)])
    else:
        reg = ['Lam', 'S2', 'S3', 'S3p']; ang = 180
        assert gash_move(reg, deg(180), [sub(M, D), add(N, u2)], [add(sub(M, D), u1), add(add(N, u2), u1)])
    R = apply(R, reg, deg(ang))
    regy = ['TyL', 'Lam', 'TL', 'S2']        # Delta - D ; Y_f=[M-2D,M] -> Z=[M, M+2u1]
    angs = [a_ for a_ in (-120, 120) if gash_move(regy, deg(a_), [sub(M, add(D, D)), M], [M, add(M, add(u1, u1))])]
    assert len(angs) == 1; print(f"  right y_f angle = {angs[0]:+d} (text: rho' = -120)"); ok_all &= (angs[0] == -120)
    R = apply(R, regy, deg(angs[0]))
    FR = ['TR', 'TM', 'Tap', 'S3']
    assert gash_move(FR, deg(180), [M, add(M, add(u1, u1))], [add(M, D), add(add(M, add(u1, u1)), D)])
    R = apply(R, FR, deg(180))
    # compare up to square ids (a square is identified by its label dict and its two positions)
    norm = lambda s: {t: (c[0], c[1]) if c[0] == 'pure' else ('sq', tuple(sorted(c[2].items())),
                      frozenset(u for u, d in s.items() if d is c or (d[0] == 'sq' and d[1] == c[1] and d[2] == c[2])))
                      for t, c in s.items()}
    nL, nR = norm(L), norm(R)
    diff = [t for t in nL if nL[t] != nR[t]]
    print("  LEFT :", {t: (c[1] if c[0] == 'pure' else c[1]) for t, c in nL.items()})
    print("  RIGHT:", {t: (c[1] if c[0] == 'pure' else c[1]) for t, c in nR.items()})
    print("  squares L:", sorted({(tuple(sorted(c[2])), c[1]) for c in nL.values() if c[0] == 'sq'}))
    print("  squares R:", sorted({(tuple(sorted(c[2])), c[1]) for c in nR.values() if c[0] == 'sq'}))
    print("  positions differing:", diff or 'none')
    ok_all &= check_labels(L, 'W_L zone') & check_labels(R, 'W_R zone')
    ok_all &= not diff
print("ALL OK" if ok_all else "MISMATCH")
