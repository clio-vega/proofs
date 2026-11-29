"""Render tau's labelled picture near the arms for a few corners where both arms enter W (or given filter).
Cell (a,b) = parallelogram p+[0,1]^2, split into L=(p,p+(1,0),p+(0,1)) and U=(p+(1,0),p+(0,1),p+(1,1)).
Char per triangle: type 0/1/m (m = half of a square image), uppercase-ish marks: B-arm 'B', C-arm 'C' shown in a 2nd grid.
usage: render.py S0 S1 MODE(both|B|C|none) NMAX"""
import sys
MODE, NMAX = sys.argv[3], int(sys.argv[4])
sys.argv = [sys.argv[0], sys.argv[1], sys.argv[2]]
src = open('/home/clio/projects/proofs/code-1128c2-Q585-SW/gcheck.py').read().split("st = Counter(); S0, S1")[0]
exec(src)
S0, S1 = int(sys.argv[1]), int(sys.argv[2])
def dv(g): return (g[2][0]-g[0][0], g[2][1]-g[0][1])
def picture(b):
    pic = {}
    for t, (kind, vs) in b.tiles.items():
        if kind == 'rh': continue
        if kind == 'tri':
            lat = 0 if all(P[2] == vs[0][2] and P[3] == vs[0][3] for P in vs) else 1
            pic[frozenset(P2(P) for P in vs)] = str(lat)
        else:
            for tri in units([(kind, vs)]): pic[tri] = 'm'
    return pic
def LU(p):
    a, b = p
    return frozenset(((a,b),(a+1,b),(a,b+1))), frozenset(((a+1,b),(a,b+1),(a+1,b+1)))
n = 0
for k, (key, b0) in enumerate(census()):
    if k < S0 or k >= S1 or n >= NMAX: continue
    for b, dirs in closure(b0):
        if n >= NMAX: break
        S = set(b.nest[0]['pos'])
        for x in corners(S):
            XB = jreg(copy.deepcopy(b), x, dirs['B']); XC = jreg(copy.deepcopy(b), x, dirs['C'])
            d0 = dv(XB[0][1])
            f = next((i for i in range(len(XB)) if i+1 < len(XB) and dv(XB[i+1][1]) not in (d0, (-d0[0], -d0[1]))), len(XB)-1)
            if len(XB) <= f+1: continue
            M = XB[f][1][1]; V = (M[0]+2, M[1]-1)
            armB = set().union(*[r[0] for r in XB[f+1:]]); armC = set().union(*[r[0] for r in XC[f+2:]]) if len(XC) > f+2 else set()
            inW = lambda t: all(p[0]+p[1] >= V[0]+V[1] and p[1] <= V[1] for p in t)
            wB = any(inW(t) for t in armB); wC = any(inW(t) for t in armC)
            if not {'both': wB and wC, 'B': wB and not wC, 'C': wC and not wB, 'none': not wB and not wC}[MODE]: continue
            n += 1; pic = picture(b)
            pts = [p for t in pic for p in t]; amax = max(p[0] for p in pts); bmax = max(p[1] for p in pts)
            print(f"=== census {k} corner {x} f={f} M={M} V={V}  B-gashes:", [ (r[1][0], r[1][2]) for r in XB[f+1:]], "C-gashes:", [(r[1][0], r[1][2]) for r in XC[f+1:]])
            for bb in range(bmax, -1, -1):
                row1 = []; row2 = []
                for a in range(0, amax+1):
                    L, U = LU((a, bb))
                    c1 = (pic.get(L, '.') + pic.get(U, '.'))
                    m = lambda t: ('B' if t in armB else '') + ('C' if t in armC else '')
                    c2 = ''.join((m(t) or ('*' if t in XB[f][0] else ('t' if any(t in r[0] for r in XB[:f]) else '.')))[:1] for t in (L, U))
                    row1.append(c1); row2.append(c2)
                print(f"b={bb:2d} " + ' '.join(row1) + "    " + ' '.join(row2))
            print("      " + ' '.join(f"{a:<2d}" for a in range(amax+1)))
            if n >= NMAX: break
