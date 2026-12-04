"""Check the reflection rho (angle t -> 150 - t) maps H(n,d) onto H(n,n-d), nest A->A (transpose), B<->C."""
import sys
sys.path.insert(0, '/home/clio/projects/code-1005c3-mosaic')
import mosaic as M
def rho(v):  # u0->u150=(0,0,-1,1), u60->u90=(0,0,0,1), u30->u120=(-1,1,0,0), u90->u60=(0,1,0,0)
    a,b,c,e = v
    return (-c, c+e, -a, a+b)
for t in M.ANGLES: assert rho(M.DIR[t]) == M.DIR[(150 - t) % 360], t
ok = True
for n in range(2, 9):
    for d in range(1, n):
        V, N = M.hexagon(n, d); V2, N2 = M.hexagon(n, n-d)
        ok &= {rho(v) for v in V} == set(V2)
        for (X, Y) in (('A','A'), ('B','C'), ('C','B')):
            for i in range(d):
                for j in range(n-d):
                    cell = M.nest_cell(N[X], i, j)
                    ok &= M.canon(tuple(rho(v) for v in cell)) == M.nest_cell(N2[Y], j, i)
print('rho OK' if ok else 'rho FAIL')
