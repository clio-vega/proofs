import sympy as sp
u,beta,xi,xj = sp.symbols('u beta x_i x_j'); I2=sp.eye(2)
P = sp.Matrix([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]])
def Rmat(a,b,c,cp,bp,ap):          # GK's (R):  rows (00,01,10,11)
    return sp.Matrix([[a,0,0,0],[0,b,c,0],[0,cp,bp,0],[0,0,0,ap]])
def act(Rm,N,i):
    ops=[I2]*(i-1)+[Rm]+[I2]*(N-i-1); out=ops[0]
    for o in ops[1:]: out=sp.Matrix(sp.kronecker_product(out,o))
    return out

print("=== Gorbounov-Korff 1408.4718, table (ybesolns), row R'(x_i,x_i') ===")
print("    a=1, b=u, c=1, c'=1+beta*u, b'=0, a'=1     with u = x_i (-) x_i'")
Rp = Rmat(1,u,1,1+beta*u,0,1); Rc = P*Rp
print("R' ="); sp.pprint(Rp); print("Rcheck' = P R' ="); sp.pprint(Rc)
print("\nidempotency defect Rcheck'^2 - Rcheck' :")
D = sp.expand(Rc*Rc - Rc); sp.pprint(sp.factor(D))
R1=act(Rc,3,1); R2=act(Rc,3,2)
B = sp.factor(sp.expand(R1*R2*R1 - R2*R1*R2))
nz = sorted(set(sp.factor(e) for e in B if sp.expand(e)!=0), key=str)
print("\nbraid defect, distinct nonzero entries:", nz)
print("\n=> constant braid relation holds iff  u*(1+beta*u) = 0 ;  i.e. u=0 or u=-1/beta")
print("   idempotency holds iff (from above):", sp.solve([sp.expand(e) for e in D],[u]))

print("\n--- u = 0 ---")
sp.pprint(sp.simplify(Rc.subs(u,0)))
print("   is the identity:", sp.simplify(Rc.subs(u,0))==sp.eye(4))

print("\n--- u = -1/beta  (needs beta != 0) ---")
Rc0 = sp.simplify(Rc.subs(u,-1/beta)); sp.pprint(Rc0)
print("   idempotent:", sp.simplify(Rc0*Rc0-Rc0)==sp.zeros(4,4))
A=act(Rc0,3,1);Bb=act(Rc0,3,2)
print("   braided   :", sp.simplify(A*Bb*A-Bb*A*Bb)==sp.zeros(8,8))

print("\n--- beta = -1 (K-theory / Grothendieck),  u = -1/beta = 1 ---")
RcK = sp.simplify(Rc.subs({beta:-1,u:1})); sp.pprint(RcK)
pi = sp.Matrix([[1,0,0,0],[0,0,0,0],[0,1,1,0],[0,0,0,1]])   # anti-sorting generator, from words
print("   EQUALS the 0-Hecke anti-sorting generator pi on the nose:", RcK==pi)

print("\n=== Baxter invariants of GK (quadrics), their eq. (quadrics) ===")
a,b,c,cp,bp,ap = 1,u,1,1+beta*u,0,1
Delta = sp.simplify((a*ap+b*bp-c*cp)/(2*a*b)); Gamma = sp.simplify(ap*bp/(a*b))
print("   Delta =", Delta, "   (GK state Delta = -beta/2)   Gamma =", Gamma)
print("   free-fermion <=> Delta=0 <=> beta=0 : GK say exactly this.")
print("   at the 0-Hecke point u=-1/beta: Delta =", sp.simplify(Delta), " Gamma =", Gamma)

print("\n=== BBBG 1902.01795 Fig. crystalrmatrix: only DEGENERATE 0-Hecke points ===")
zi,zj=sp.symbols('z_i z_j')
for (vi,vj) in [(1,0),(0,1),(1,1),(0,0)]:
    A1,B1,C1,C2,B2,A2 = vi, vi-vj, vj, vi, 0, vj
    M = sp.Matrix([[A1,0,0,0],[0,C2,B2,0],[0,B1,C1,0],[0,0,0,A2]])
    print("   z_i=%s z_j=%s : a1=%s a2=%s b1=%s b2=%s c1=%s c2=%s  idem=%s  N=%s"%(
        vi,vj,A1,A2,B1,B2,C1,C2, M*M==M, A1*A2+B1*B2-C1*C2))
print("   (a1*a2 = 0 in every idempotent case => DEGENERATE, as Thm 4 predicts)")
