"""Danilov-Koshevoy math/0703414 (tropicFZ.tex), implemented from the source read first-hand.

Pi      l.166: integer (i,j,k), i == j == k (mod 2), 0 <= k <= n, k <= i,j <= 2n-k
(trop)  l.453: f(i-1,j-1,k) + f(i+1,j+1,k)
               = max( f(i,j,k-1)+f(i,j,k+1), f(i-1,j+1,k)+f(i+1,j-1,k) )
alpha   l.197: alpha(i,j)      = (2i-min(i,j), 2j-min(i,j), min(i,j))        faces ABE u ACE
beta    l.217: beta(it,jt)     = (2n-2it+m, 2n-2jt+m, m), m=min(it,jt)       faces DBE u DCE
Printed matrices in the paper: rows top->bottom are j=n..0, cols left->right are i=0..n.
"""

def in_Pi(p, n):
    i, j, k = p
    return (i - k) % 2 == 0 and (j - k) % 2 == 0 and 0 <= k <= n and k <= i <= 2*n-k and k <= j <= 2*n-k

def alpha(i, j):
    m = min(i, j); return (2*i-m, 2*j-m, m)

def beta(i, j, n):
    m = min(i, j); return (2*n-2*i+m, 2*n-2*j+m, m)

def centres(n):
    """Pi' : octahedron centres.  l.491: 0<k<n, k<=i,j<=2n-k, and i,j differ from k mod 2."""
    out = []
    for k in range(1, n):
        for i in range(k, 2*n-k+1):
            if (i-k) % 2 == 0: continue
            for j in range(k, 2*n-k+1):
                if (j-k) % 2 == 0: continue
                out.append((i, j, k))
    return out

def mat_to_g(rows):
    """paper layout (rows top->bottom = j=n..0) -> dict g[(i,j)]"""
    n = len(rows)-1
    return {(i, n-r): v for r, row in enumerate(rows) for i, v in enumerate(row)}

def g_to_mat(g, n):
    return [[g[(i, j)] for i in range(n+1)] for j in range(n, -1, -1)]

def propagate(g, n, rule='std'):
    """f on Pi from g on the alpha-faces, by (trop) solved for the (+1,+1,0) end of the
    propagation diagonal.  Lesions mis-state the rule; the target vertex is unchanged."""
    f = {}
    for i in range(2*n+1):
        for j in range(2*n+1):
            if in_Pi((i, j, 0), n): f[(i, j, 0)] = 0.0       # f(*,*,0)=0
    for i in range(n+1):
        for j in range(n+1):
            f[alpha(i, j)] = float(g[(i, j)])
    todo = list(centres(n)); stalled = 0
    while todo and stalled <= len(todo):
        i, j, k = todo.pop(0)
        tgt = (i+1, j+1, k)
        A, Vm, Vp, B1, B2 = (i-1, j-1, k), (i, j, k-1), (i, j, k+1), (i-1, j+1, k), (i+1, j-1, k)
        src = [A, Vm, Vp, B1, B2]
        if not in_Pi(tgt, n) or any(not in_Pi(p, n) for p in src):
            stalled += 1; continue
        if tgt in f:
            stalled += 1; continue
        if any(p not in f for p in src):
            todo.append((i, j, k)); stalled += 1; continue
        a, vm, vp, b1, b2 = (f[p] for p in src)
        if rule == 'std':      f[tgt] = max(vm+vp, b1+b2) - a      # DK (trop), l.453
        elif rule == 'swap':   f[tgt] = max(b1+vp, vm+b2) - a      # LESION: diagonals crossed
        elif rule == 'min':    f[tgt] = min(vm+vp, b1+b2) - a      # LESION: min-plus
        elif rule == 'vertonly': f[tgt] = vm+vp - a                # LESION: drop the max
        else: raise ValueError(rule)
        stalled = 0
    return f

def read_h(f, n):
    return {(i, j): f[beta(i, j, n)] for i in range(n+1) for j in range(n+1) if beta(i, j, n) in f}

# ---- the two discrete-convexity classes, literally as printed ----
def supermod_sites(g, n):
    """l.520  g(i,j)-g(i-1,j)-g(i,j-1)+g(i-1,j-1) >= 0"""
    for i in range(1, n+1):
        for j in range(1, n+1):
            yield (i, j), g[(i, j)]-g[(i-1, j)]-g[(i, j-1)]+g[(i-1, j-1)]

def inframod_sites(h, n):
    """l.760-769, both printed inequalities, only where every term is defined."""
    for i in range(n+1):
        for j in range(n+1):
            if all(p in h for p in [(i, j), (i+1, j), (i, j-1), (i+1, j+1)]):
                yield ('I', i, j), h[(i, j)]+h[(i+1, j)]-h[(i, j-1)]-h[(i+1, j+1)]
            if all(p in h for p in [(i, j), (i, j+1), (i-1, j), (i+1, j+1)]):
                yield ('II', i, j), h[(i, j)]+h[(i, j+1)]-h[(i-1, j)]-h[(i+1, j+1)]

def partial_d(h, n):
    """p = d_d h on {1..n}^2 ;  p(i,j) = h(i,j)-h(i-1,j-1)"""
    return {(i, j): h[(i, j)]-h[(i-1, j-1)] for i in range(1, n+1) for j in range(1, n+1)}
