import sympy as sp
u,beta,q = sp.symbols('u beta q'); I2=sp.eye(2)
# GK 1408.4718, proof of Prop 5.2 (sec 5, 2nd numbered env, line 3625), verbatim matrix
# with u = t_{j+1} (-) t_j  and  q^{-delta_{j,N}} = 1  for j < N.
rhat = sp.Matrix([[1,0,0,0],[0,1+beta*u,0,0],[0,u,1,0],[0,0,0,1]])
print("GK r-hat_j ="); sp.pprint(rhat)
print("\n(quad_relation)  rhat^2 - (2+beta u) rhat + (1+beta u) = 0 :",
      sp.simplify(rhat*rhat-(2+beta*u)*rhat+(1+beta*u)*sp.eye(4))==sp.zeros(4,4))
print("eigenvalues:", sp.Matrix(rhat).eigenvals(), "   det =", sp.factor(rhat.det()))
print("\n=> rhat is IDEMPOTENT  <=>  its two eigenvalues are {0,1}  <=>  1+beta*u = 0.")
print("   and  det rhat = 1+beta*u,  so this is EXACTLY where rhat stops being invertible,")
print("   i.e. exactly where GK's relation (inv_relation) (s_j (x) 1) rhat = rhat^{-1}(s_j (x) 1),")
print("   hence the symmetric group action of their Cor 5.3, ceases to exist.")

sub = {u: -1/beta}
r0 = sp.simplify(rhat.subs(sub))
print("\nrhat at u = -1/beta :"); sp.pprint(r0)
print("  idempotent:", sp.simplify(r0*r0-r0)==sp.zeros(4,4), "  det:", sp.simplify(r0.det()))
def act(Rm,N,i):
    ops=[I2]*(i-1)+[Rm]+[I2]*(N-i-1); out=ops[0]
    for o in ops[1:]: out=sp.Matrix(sp.kronecker_product(out,o))
    return out
A,B=act(r0,3,1),act(r0,3,2)
print("  constant braid relation:", sp.simplify(A*B*A-B*A*B)==sp.zeros(8,8))
print("\nat beta=-1 (K-theory, GK's nil-Hecke specialisation), u = 1 :")
pi = sp.Matrix([[1,0,0,0],[0,0,0,0],[0,1,1,0],[0,0,0,1]])
print("  rhat = pi (anti-sorting 0-Hecke generator) :", sp.simplify(rhat.subs({beta:-1,u:1}))==pi)
print("\n=== is the IDEMPOTENT spectral value the ONLY braided one on the GK curve? ===")
Aa,Bb=act(rhat,3,1),act(rhat,3,2)
defect=[sp.factor(e) for e in sp.expand(Aa*Bb*Aa-Bb*Aa*Bb) if sp.expand(e)!=0]
print("  braid defect entries:", sorted(set(map(str,defect))))
print("  vanishing locus:", sp.solve(sp.Eq(u*(1+beta*u),0),u))
