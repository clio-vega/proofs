"""Derived-slide fixture for TworowD4Kernel.Q602Remove: predict pathIter/pathLen
before asserting them by `decide` in Lean.  Model matches the Lean one exactly:
rows 1-indexed (row 0 virtual), columns 0-indexed, (r,c) in nu iff c < w r."""
INF = 10**9

def W(r): return 3 if r <= 2 else (2 if r == 3 else 0)
def A(r, c):
    if r == 1: return 1 if c == 2 else 0
    if r == 2: return c
    if r == 3: return c + 2
    return 0

def step(x):
    r, c = x
    dIn, rIn = c < W(r+1), c+1 < W(r)
    if dIn:
        if rIn:
            return (r+1, c) if A(r+1, c) <= A(r, c+1) else (r, c+1)
        return (r+1, c)
    return (r, c+1) if rIn else None

def rowLen(r, j): return sum(1 for c in range(W(r)) if A(r, c) <= j)

p0 = (1, 1)
path, x = [p0], p0
while True:
    nx = step(x)
    if nx is None: break
    path.append(nx); x = nx
L = len(path) - 1
entry = [A(r, c) for (r, c) in path]
print("nu widths  :", [W(r) for r in range(5)])
print("rows of A  :", [[A(r, c) for c in range(W(r))] for r in range(4)])
print("path       :", path, " L =", L)
print("entries    :", entry)
sidx = [max(s for s in range(L+1) if entry[s] <= j) for j in range(5)]
print("s(j), j<=4 :", sidx)
print("r_j, j<=4  :", [path[s][0] for s in sidx])
print("tie at s=0 :", A(2,1) == A(1,2), "(D =", A(2,1), ", R =", A(1,2), "-> down)")
print("chain lam^(j)_r, r=1..3:")
for j in range(4):
    print("   j=%d:" % j, [rowLen(r, j) for r in (1,2,3)])
