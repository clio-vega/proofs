import sympy as sp, itertools
t,q = sp.symbols('t q')
I2=sp.eye(2)
def Rc(A1,A2,B1,B2,C1,C2):
    return sp.Matrix([[A1,0,0,0],[0,C2,B2,0],[0,B1,C1,0],[0,0,0,A2]])
def act(Rm,N,i):           # Rm in positions (i,i+1), 1-indexed, on (k^2)^{(x)}N
    ops=[I2]*(i-1)+[Rm]+[I2]*(N-i-1)
    out=ops[0]
    for o in ops[1:]: out=sp.Matrix(sp.kronecker_product(out,o))
    return out

print("=== 1. inv-gauge:  G = diag(t^inv(w))  conjugates Rcheck_{b1=1} to Rcheck_{b1=t} ===")
for N in (2,3,4):
    words=list(itertools.product([1,2],repeat=N))
    inv=[sum(1 for i in range(N) for j in range(i+1,N) if w[i]<w[j]) for w in words]
    # NOTE: our pi turns an ASCENT 12 into 21, so the statistic that increases is #ascents->  co-inversions
    G=sp.diag(*[t**e for e in inv])
    ok=True
    for i in range(1,N):
        L=act(Rc(1,1,1,0,1,0),N,i); Rt=act(Rc(1,1,t,0,1,0),N,i)
        if sp.simplify(G*L*G.inv()-Rt)!=sp.zeros(2**N,2**N): ok=False
    print("  N=%d : G Rcheck_1^{(i)} G^-1 == Rcheck_t^{(i)} for all i :"%N, ok)

print("\n=== 2. the rep really is the anti-sorting action of H_N(0) on words ===")
for N in (3,4):
    words=[''.join(map(str,w)) for w in itertools.product([1,2],repeat=N)]
    idx={w:k for k,w in enumerate(words)}
    for i in range(1,N):
        M=act(Rc(1,1,1,0,1,0),N,i)
        for w in words:
            tgt = w[:i-1]+w[i]+w[i-1]+w[i+1:] if w[i-1]<w[i] else w
            col=M[:,idx[w]]
            assert col == sp.Matrix([1 if k==idx[tgt] else 0 for k in range(len(words))]), (N,i,w)
    # braid + idempotency of the full operators
    ops=[act(Rc(1,1,1,0,1,0),N,i) for i in range(1,N)]
    assert all(o*o==o for o in ops)
    assert all(ops[i]*ops[i+1]*ops[i]==ops[i+1]*ops[i]*ops[i+1] for i in range(len(ops)-1))
    assert all(ops[i]*ops[j]==ops[j]*ops[i] for i in range(len(ops)) for j in range(len(ops)) if abs(i-j)>1)
    print("  N=%d : matches anti-sorting on all %d words; pi_i^2=pi_i, braid, far commutation : OK"%(N,len(words)))

print("\n=== 3. BBBG Fig. crystalrmatrix decoded (weights z_j, z_i, z_i-z_j, z_i, z_j) ===")
zi,zj=sp.symbols('z_i z_j')
A1,B1,C1,C2,B2,A2 = zi, zi-zj, zj, zi, 0, zj
print("  a1=%s a2=%s b1=%s b2=%s c1=%s c2=%s"%(A1,A2,B1,B2,C1,C2))
print("  N_ff =", sp.expand(A1*A2+B1*B2-C1*C2), "  (0 => FREE-FERMIONIC)")
print("  nonzero weights:", 6-[A1,A2,B1,B2,C1,C2].count(0), "-> five-vertex")
print("  idempotent?", sp.simplify(Rc(A1,A2,B1,B2,C1,C2)**2-Rc(A1,A2,B1,B2,C1,C2))==sp.zeros(4,4))

print("\n=== 4. Hecke interpolation: a1=a2=-1, c1=-1, c2=q, b1=1, b2=0 ===")
H = Rc(-1,-1,1,0,-1,q)
print("  Hecke relation  Rc^2 == (q-1)Rc + q :", sp.simplify(H*H-((q-1)*H+q*sp.eye(4)))==sp.zeros(4,4))
H1=act(H,3,1); H2=act(H,3,2)
print("  braid relation :", sp.simplify(H1*H2*H1-H2*H1*H2)==sp.zeros(8,8))
print("  eigenvalues of Rc(q):", sp.Matrix(H).eigenvals())
Nq = sp.expand((-1)*(-1) + 1*0 - (-1)*q)
print("  free-fermion defect N(q) =", Nq, " -> vanishes iff q =", sp.solve(Nq,q))
print("  at q=0:  -Rc(0) ="); sp.pprint(-H.subs(q,0))
print("  equals the standard 0-Hecke point with b1=-1 (inv-gauge of b1=1):",
      (-H.subs(q,0))==Rc(1,1,-1,0,1,0))
