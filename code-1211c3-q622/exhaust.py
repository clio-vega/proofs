import numpy as np, itertools, random
# Exhaustive check over F_p of:  (Rcheck idempotent AND braided) <=> claimed classification.
# Braid/idempotency are tested by ACTUAL 8x8 / 4x4 matrix products mod p (no reliance on
# the symbolic derivation).
def run(p):
    I2=np.eye(2,dtype=np.int64)
    def Rc(A1,A2,B1,B2,C1,C2):
        return np.array([[A1,0,0,0],[0,C2,B2,0],[0,B1,C1,0],[0,0,0,A2]],dtype=np.int64)%p
    def kron(a,b): return np.kron(a,b)%p
    nsol=0; bad=[]
    inv_set={0,1}
    for prm in itertools.product(range(p),repeat=6):
        A1,A2,B1,B2,C1,C2=prm
        R=Rc(*prm)
        if not np.array_equal((R@R)%p, R): continue
        R1=kron(R,I2); R2=kron(I2,R)
        if not np.array_equal((R1@R2@R1)%p,(R2@R1@R2)%p): continue
        nsol+=1
        # claimed: a1,a2 in {0,1}; and ( M=0 | M=I | ({c1,c2}={0,1} and b1*b2=0) )
        Mz = (B1==0 and B2==0 and C1==0 and C2==0)
        Mi = (B1==0 and B2==0 and C1==1 and C2==1)
        fA = ({C1,C2}=={0,1} and (B1*B2)%p==0)
        pred = (A1 in inv_set and A2 in inv_set) and (Mz or Mi or fA)
        if not pred: bad.append(prm)
    # and the converse: every claimed point is a solution
    miss=[]
    for prm in itertools.product(range(p),repeat=6):
        A1,A2,B1,B2,C1,C2=prm
        Mz=(B1==0 and B2==0 and C1==0 and C2==0); Mi=(B1==0 and B2==0 and C1==1 and C2==1)
        fA=({C1,C2}=={0,1} and (B1*B2)%p==0)
        if not((A1 in inv_set and A2 in inv_set) and (Mz or Mi or fA)): continue
        R=Rc(*prm); R1=kron(R,I2); R2=kron(I2,R)
        if not(np.array_equal((R@R)%p,R) and np.array_equal((R1@R2@R1)%p,(R2@R1@R2)%p)):
            miss.append(prm)
    return nsol,bad,miss

for p in (5,7,11):
    n,bad,miss = run(p)
    print("F_%-2d : %6d solutions of {idempotent & braided};  solutions NOT in claimed class: %d ;  claimed points that FAIL: %d"
          %(p,n,len(bad),len(miss)))
    for x in bad[:5]: print("      unexplained:",x)
    for x in miss[:5]: print("      false claim:",x)

print("\n=== no genuine six-vertex constant-braid solution: exhaustive over F_p, all 6 weights nonzero ===")
for p in (5,7,11,13):
    I2=np.eye(2,dtype=np.int64); found=[]
    for prm in itertools.product(range(1,p),repeat=6):
        A1,A2,B1,B2,C1,C2=prm
        R=np.array([[A1,0,0,0],[0,C2,B2,0],[0,B1,C1,0],[0,0,0,A2]],dtype=np.int64)%p
        R1=np.kron(R,I2)%p; R2=np.kron(I2,R)%p
        if np.array_equal((R1@R2@R1)%p,(R2@R1@R2)%p): found.append(prm)
    print("  F_%-2d : all-weights-nonzero braided solutions: %d"%(p,len(found)), found[:4])
