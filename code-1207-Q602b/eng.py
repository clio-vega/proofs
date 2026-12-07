"""Engine access + readout, for PROVE 2026-12-07 c1 (Q602b).
Coordinates: the engine's nest-A frame is (i,j) = (column-1, row-1): g is weakly increasing
along i (within a row) and strictly increasing along j (down a column).  Iwao's (r,c) = (j+1, i+1).
"""
import sys, copy
for p in ('/home/clio/projects/proofs/code-1130-Q585-K1',
          '/home/clio/projects/proofs/code-1130c2-Q585-ACM',
          '/home/clio/projects/proofs/code-1202-Q585-phibar',
          '/home/clio/projects/proofs/code-1113-Q585-H1',
          '/home/clio/projects/proofs/code-1112c2-Q585'):
    sys.path.insert(0, p)
from common import *            # noqa
from wake import send           # noqa
from collections import Counter

SGN, DIR = -1, 'S'

def g_of(board):
    """the readout g(M): migrate nest C's unique flock into nest A; labels at the new A cells."""
    b = copy.deepcopy(board); u, w = b.nest[2]['u'], b.nest[2]['w']
    E_ = tuple(SGN*a for a in u); N_ = tuple(SGN*a for a in w)
    fl = unique_flock(b, 2, E_, N_)
    dst, out, fr_, boxes, s_ = migrate_flock(b, 2, fl, E_, N_, DIR)
    assert dst == 0, dst
    return {ij: out[t] for ij, t in b.nest[0]['pos'].items() if t in out}

def semistd(g):
    return all(((i+1,j) not in g or g[(i+1,j)] >= v) and ((i,j+1) not in g or g[(i,j+1)] > v)
               for (i,j), v in g.items())

def fslide(g, c):
    """forward (inward) jdt slide of g into the hole c; tie -> the j+1 (lower row) neighbour moves.
    Returns (new g, vacated cell)."""
    g = dict(g); h = c
    while True:
        rt = (h[0]+1, h[1]); dn = (h[0], h[1]+1)
        cand = [x for x in (rt, dn) if x in g]
        if not cand: return g, h
        if len(cand) == 2: x = dn if g[dn] <= g[rt] else rt
        else: x = cand[0]
        g[h] = g.pop(x); h = x

def rslide(g, e):
    """reverse (outward) slide: hole starts at e (outside theta), pulls the LARGER of the
    (i-1,j) / (i,j-1) neighbours; tie -> the (i,j-1) neighbour (inverse of fslide's tie)."""
    g = dict(g); h = e
    while True:
        lf = (h[0]-1, h[1]); up = (h[0], h[1]-1)
        cand = [x for x in (lf, up) if x in g]
        if not cand: return g, h
        if len(cand) == 2: x = up if g[up] >= g[lf] else lf
        else: x = cand[0]
        g[h] = g.pop(x); h = x

def corners(nu):
    return [c for c in nu if (c[0]+1,c[1]) not in nu and (c[0],c[1]+1) not in nu]

def std(g):
    """standardisation: order cells by (value, i) -- i.e. (value, column).  dict cell -> 1..n."""
    order = sorted(g, key=lambda ij: (g[ij], ij[0]))
    return {ij: k+1 for k, ij in enumerate(order)}

def destd(G, content):
    """inverse of std given the content (c_1,c_2,...): labels in block k get value k."""
    out = {}; bnd = []; s = 0
    for v in content: s += v; bnd.append(s)
    for ij, t in G.items():
        k = next(k for k, b in enumerate(bnd) if t <= b)
        out[ij] = k+1
    return out

def content_of(g, n=None):
    C = Counter(g.values()); m = max(C) if C else 0
    return tuple(C[i] for i in range(1, (n or m)+1))

def rectify(g, nu):
    """rectify g on theta/nu by emptying nu with repeated inward slides (any order)."""
    g = dict(g); nu = set(nu)
    while nu:
        c = corners(nu)[0]
        g, _ = fslide(g, c); nu.discard(c)
    return g

def can_tab(shape):
    """Can(kappa) in (i,j)=(col-1,row-1) coords: row j filled with j+1."""
    return {(i, j): j+1 for j, L in enumerate(shape) for i in range(L)}

def shape_of(g):
    rows = Counter(j for (i, j) in g)
    return tuple(rows[j] for j in range(max(rows)+1)) if rows else ()
