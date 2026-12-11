import sympy as sp

a1,a2,b1,b2,c1,c2 = sp.symbols('a1 a2 b1 b2 c1 c2')

# CONVENTION (Baxter / Fan-Wu).  Basis of V (x) V : (11,12,21,22).
# R preserves the number of 2's.  a1,a2 = corner weights; b1,b2 = DIAGONAL of the
# middle block; c1,c2 = OFF-DIAGONAL of the middle block.
R = sp.Matrix([[a1,0,0,0],
               [0,b1,c1,0],
               [0,c2,b2,0],
               [0,0,0,a2]])
P = sp.Matrix([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]])
Rc = P*R                       # \check R = P R
I2 = sp.eye(2)
R1 = sp.Matrix(sp.BlockDiagMatrix(Rc, Rc))          # wrong: need kron
R1 = sp.Matrix(sp.kronecker_product(Rc, I2))        # acts on positions (1,2)
R2 = sp.Matrix(sp.kronecker_product(I2, Rc))        # acts on positions (2,3)

print("Rcheck =");  sp.pprint(Rc)
Mid = Rc[1:3,1:3]
print("middle block M of Rcheck ="); sp.pprint(Mid)
print("tr M =", sp.expand(Mid.trace()), "   det M =", sp.expand(Mid.det()))
print("det Rcheck =", sp.factor(Rc.det()), "  det R =", sp.factor(R.det()))
N = sp.expand(a1*a2 + b1*b2 - c1*c2)
print("free-fermion defect N =", N, "   a1*a2 - det M =", sp.expand(a1*a2-Mid.det()))

idem = [sp.expand(e) for e in (Rc*Rc - Rc)]
idem = sorted(set(e for e in idem if e != 0), key=str)
print("\nIDEMPOTENCY equations (distinct, nonzero):")
for e in idem: print("   ", sp.factor(e))

braid = [sp.expand(e) for e in (R1*R2*R1 - R2*R1*R2)]
braid = sorted(set(e for e in braid if e != 0), key=str)
print("\nBRAID equations:", len(braid), "distinct nonzero")
for e in braid: print("   ", sp.factor(e))
