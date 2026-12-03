"""Exact interior-overlap test for lattice tiles, in Q(sqrt3) (second implementation for Lemma REV(c)).
Rotate the plane by e^{-i pi/12}: phi(P) e^{-i pi/12} = tri(P0) + e^{-i pi/6} tri(P1), all coordinates in Q(sqrt3).
Edges of a tile = vertex pairs differing by a lattice unit in one component (as localenum.edges_of). Convex polygons have
disjoint interiors iff some edge normal (of either) separates them weakly (SAT), decided exactly."""
from fractions import Fraction as Fr
import itertools
class Q3:
    __slots__ = ('a', 'b')            # a + b*sqrt3
    def __init__(s, a, b=0): s.a = Fr(a); s.b = Fr(b)
    def __add__(s, o): return Q3(s.a+o.a, s.b+o.b)
    def __sub__(s, o): return Q3(s.a-o.a, s.b-o.b)
    def __mul__(s, o): return Q3(s.a*o.a + 3*s.b*o.b, s.a*o.b + s.b*o.a)
    def sign(s):
        a, b = s.a, s.b
        if a >= 0 and b >= 0: return 0 if (a == 0 and b == 0) else 1
        if a <= 0 and b <= 0: return -1
        if a > 0: return 1 if a*a > 3*b*b else (-1 if a*a < 3*b*b else 0)
        return 1 if 3*b*b > a*a else (-1 if 3*b*b < a*a else 0)
H = Fr(1, 2)
def tri(a, b): return (Q3(a) + Q3(b*H), Q3(0, b*H))           # a + b*zeta, zeta = 1/2 + i sqrt3/2
ROT = (Q3(0, H), Q3(-H))                                         # e^{-i pi/6} = sqrt3/2 - i/2
def cmul(z, w): return (z[0]*w[0] - z[1]*w[1], z[0]*w[1] + z[1]*w[0])
def pt(P):
    z0 = tri(*P[:2]); z1 = cmul(tri(*P[2:]), ROT); return (z0[0]+z1[0], z0[1]+z1[1])
UNITS = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
def edges(V):
    out = []
    for P, Q in itertools.combinations(V, 2):
        d = tuple(q-p for p, q in zip(P, Q))
        if (d[2:] == (0, 0) and d[:2] in UNITS) or (d[:2] == (0, 0) and d[2:] in UNITS): out.append((P, Q))
    return out
def overlap(s, t):
    A = [pt(P) for P in s[1]]; B = [pt(P) for P in t[1]]
    for P, Q in edges(s[1]) + edges(t[1]):
        p, q = pt(P), pt(Q); n = (q[1]-p[1], p[0]-q[0])      # normal
        pa = [x[0]*n[0] + x[1]*n[1] for x in A]; pb = [x[0]*n[0] + x[1]*n[1] for x in B]
        def le(u, v): return (u - v).sign() <= 0
        maxa = pa[0]; mina = pa[0]
        for v in pa:
            if (v - maxa).sign() > 0: maxa = v
            if (v - mina).sign() < 0: mina = v
        maxb = pb[0]; minb = pb[0]
        for v in pb:
            if (v - maxb).sign() > 0: maxb = v
            if (v - minb).sign() < 0: minb = v
        if le(maxa, minb) or le(maxb, mina): return False
    return True
