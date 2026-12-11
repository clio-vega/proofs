import sympy as sp, itertools
t,q = sp.symbols('t q'); I2=sp.eye(2)
def Rc(A1,A2,B1,B2,C1,C2):
    return sp.Matrix([[A1,0,0,0],[0,C2,B2,0],[0,B1,C1,0],[0,0,0,A2]])
def act(Rm,N,i):
    ops=[I2]*(i-1)+[Rm]+[I2]*(N-i-1); out=ops[0]
    for o in ops[1:]: out=sp.Matrix(sp.kronecker_product(out,o))
    return out
def braid_ok(Rm,N=3):
    R1=act(Rm,N,1);R2=act(Rm,N,2)
    return sp.simplify(R1*R2*R1-R2*R1*R2)==sp.zeros(2**N,2**N)

print("=== 1. inv-gauge, CORRECTED statistic: inv(w)=#{i<j : w_i > w_j} ===")
for N in (2,3,4,5):
    words=list(itertools.product([1,2],repeat=N))
    inv=[sum(1 for i in range(N) for j in range(i+1,N) if w[i]>w[j]) for w in words]
    G=sp.diag(*[t**e for e in inv]); ok=True
    for i in range(1,N):
        if sp.simplify(G*act(Rc(1,1,1,0,1,0),N,i)*G.inv()-act(Rc(1,1,t,0,1,0),N,i))!=sp.zeros(2**N,2**N):
            ok=False
    print("  N=%d :"%N, ok)

print("\n=== 2. the BRAIDED Hecke curve through the 0-Hecke point ===")
# want Rcheck with eigenvalue -1 on the 3-dim'l part (containing 11,22) and q on the line.
H = Rc(-1,-1,1,q,q-1,0)
print("  weights: a1=a2=-1, b1=1, b2=q, c1=q-1, c2=0")
print("  quadratic  Rc^2 == (q-1)Rc + q :", sp.simplify(H*H-((q-1)*H+q*sp.eye(4)))==sp.zeros(4,4))
print("  braid relation                 :", braid_ok(H))
print("  eigenvalues                    :", sp.Matrix(H).eigenvals())
print("  det Rcheck(q) =", sp.factor(H.det()))
Nq = sp.expand((-1)*(-1) + 1*q - (q-1)*0)
print("  free-fermion defect N(q) =", Nq, "  -> N=0 iff q =", sp.solve(Nq,q))
print("  -Rc(q=0) ="); sp.pprint(-H.subs(q,0))
print("  == standard 0-Hecke point (b1=-1, inv-gauge of b1=1):", (-H.subs(q,0))==Rc(1,1,-1,0,1,0))

print("\n=== 3. comparison with the STANDARD U_q(sl_2) Rcheck (a=q, eigenvalues q,-q^-1) ===")
S = Rc(q,q,1,1,q-1/q,0)
print("  braid:", braid_ok(S), "  eigenvalues:", sp.Matrix(S).eigenvals())
print("  N_std(q) =", sp.expand(q*q+1*1-(q-1/q)*0), " -> N=0 iff q^2=-1")
print("  Rcheck(q=0) of the braided curve above is -1 x (anti-sorting);")
print("  is our curve  -q * S^{-1} ?  ", sp.simplify(H - (-q)*S.inv())==sp.zeros(4,4))

print("\n=== 4. 0-Hecke locus INTERSECT free-fermion locus (N=0) ===")
a1,a2,b1,b2,c1,c2=sp.symbols('a1 a2 b1 b2 c1 c2')
print("  On the whole 0-Hecke locus b1*b2=0 and c1*c2=0 (M=0 or M=I cases: b1=b2=0),")
print("  hence N = a1*a2 - det M, and:")
for name,(C1,C2,B1,B2,dM) in {"M=0":(0,0,0,0,0),"M=I":(1,1,0,0,1),
                              "rank1 fam":('1','0','b1','0',0)}.items():
    print("    %-10s det M = %s  =>  N = a1*a2 - %s"%(name,dM,dM))
print("  so with a1=a2=1 (non-degenerate):  N=1 on the rank-1 family, N=0 only for M=I i.e. Rcheck=Id.")
print("  check Rcheck=Id: ", Rc(1,1,0,0,1,1)==sp.eye(4), " N =", 1*1+0*0-1*1)
