import sympy as sp, itertools, random
a1,a2,b1,b2,c1,c2 = sp.symbols('a1 a2 b1 b2 c1 c2')
P = sp.Matrix([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]]); I2=sp.eye(2)
def Rcheck(p):
    A1,A2,B1,B2,C1,C2 = p
    R = sp.Matrix([[A1,0,0,0],[0,B1,C1,0],[0,C2,B2,0],[0,0,0,A2]])
    return P*R
def tests(p):
    Rc = Rcheck(p)
    R1 = sp.Matrix(sp.kronecker_product(Rc,I2)); R2=sp.Matrix(sp.kronecker_product(I2,Rc))
    return sp.simplify(Rc*Rc-Rc)==sp.zeros(4,4), sp.simplify(R1*R2*R1-R2*R1*R2)==sp.zeros(8,8)

# ---- CLAIMED CLASSIFICATION ----
# a1,a2 in {0,1} and  ( M=0 )  or ( M=I )  or ( {c1,c2}={0,1} and b1*b2=0 ),
# where M = [[c2,b2],[b1,c1]] is the middle block of Rcheck.
def in_class(A1,A2,B1,B2,C1,C2):
    if A1 not in (0,1) or A2 not in (0,1): return False
    Mzero = (B1==0 and B2==0 and C1==0 and C2==0)
    Mid   = (B1==0 and B2==0 and C1==1 and C2==1)
    famA  = ({C1,C2}=={0,1} and B1*B2==0)
    return Mzero or Mid or famA

print("=== brute force over a grid of rational values ===")
vals=[0,1,-1,2,sp.Rational(1,2)]
bad=[]; nsol=0
for p in itertools.product(vals,repeat=6):
    i,br = tests(p)
    pred = in_class(*p)
    if (i and br) != pred: bad.append((p,i,br,pred))
    if i and br: nsol+=1
print("grid size", len(vals)**6, " solutions found:", nsol, " MISMATCHES:", len(bad))
for x in bad[:10]: print("   ", x)

print("\n=== random rational spot checks of the claimed families ===")
random.seed(7)
for trial in range(6):
    t = sp.Rational(random.randint(-9,9), random.randint(1,7))
    if t==0: t=sp.Integer(3)
    for (C1,C2) in [(1,0),(0,1)]:
        for (B1,B2) in [(t,0),(0,t)]:
            for (A1,A2) in [(1,1),(0,1),(1,0),(0,0)]:
                i,br = tests((A1,A2,B1,B2,C1,C2))
                assert i and br, ("FAIL",A1,A2,B1,B2,C1,C2,i,br)
print("all claimed-family points: idempotent AND braided  -- OK")

print("\n=== the standard 0-Hecke point, derived from the word action ===")
# alphabet {1,2}; T_i swaps an ASCENT, fixes a descent  (MO 406152 convention)
basis=['11','12','21','22']
cols=[]
for w in basis:
    v=[0]*4
    ww = w[1]+w[0] if w[0]<w[1] else w
    v[basis.index(ww)]=1; cols.append(v)
pi = sp.Matrix(cols).T
print("pi (columns = images of 11,12,21,22) ="); sp.pprint(pi)
print("pi^2==pi:", pi*pi==pi)
Pi1=sp.Matrix(sp.kronecker_product(pi,I2)); Pi2=sp.Matrix(sp.kronecker_product(I2,pi))
print("braid:", Pi1*Pi2*Pi1==Pi2*Pi1*Pi2)
A1,A2 = pi[0,0], pi[3,3]; M = pi[1:3,1:3]
C2,B2,B1,C1 = M[0,0],M[0,1],M[1,0],M[1,1]
print("read-off six-vertex weights:  a1=%s a2=%s b1=%s b2=%s c1=%s c2=%s"%(A1,A2,B1,B2,C1,C2))
print("in claimed class:", in_class(A1,A2,B1,B2,C1,C2))
Nff = A1*A2 + B1*B2 - C1*C2
print("free-fermion defect N =", Nff, "   det M =", M.det(), "   det Rcheck =", pi.det())
print("rank pi =", pi.rank(), "  kernel:", pi.nullspace())
