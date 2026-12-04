"""Independent census for Purbhoo Lemma 2.6 (one nest empty => unique mosaic, other two complements).
Uses only the generic polygon tiler of code-1005c3-mosaic/mosaic.py (no migration engine)."""
import sys, time
from collections import defaultdict
from math import comb
sys.path.insert(0, '/home/clio/projects/code-1005c3-mosaic')
import mosaic as M

def cells(p): return {(i,j) for i,r in enumerate(p) for j in range(r)}
def comp(p, d, m):
    """complement under (i,j)->(d-1-i, m-1-j) in the d x m box, as a partition tuple"""
    c = {(i,j) for i in range(d) for j in range(m)} - {(d-1-i, m-1-j) for (i,j) in cells(p)}
    return M._cells_to_partition(c)

def run(n, d):
    m = n - d
    t0 = time.time()
    mos = M.mosaics(n, d)
    by = defaultdict(int)
    for T, bdry in mos: by[bdry] += 1
    nboxes = comb(n, d)
    res = {}
    for k, name in enumerate('ABC'):
        empt = {b: c for b, c in by.items() if b[k] == ()}
        others = [x for x in range(3) if x != k]
        # the two other nests in cyclic order after k
        o1, o2 = (k+1) % 3, (k+2) % 3
        uniq = all(c == 1 for c in empt.values())
        compl = all(b[o2] == comp(b[o1], d, m) for b in empt)
        firsts = {b[o1] for b in empt}
        res[name] = (len(empt), uniq, compl, len(firsts) == nboxes)
    # lesion: boundaries with exactly one cell in nest A
    les = {b: c for b, c in by.items() if b[0] == (1,)}
    les_nonuniq = sum(1 for c in les.values() if c > 1)
    les_noncomp = sum(1 for b in les if b[2] != comp(b[1], d, m))
    return len(mos), res, len(les), les_nonuniq, les_noncomp, time.time()-t0

if __name__ == '__main__':
    N = int(sys.argv[1])
    for n in range(2, N+1):
        for d in range(1, n):
            tot, res, nl, nu, nc, dt = run(n, d)
            print(n, d, 'mosaics', tot, {k: v for k, v in res.items()}, 'lesion A=(1):', nl, 'nonuniq', nu, 'noncomp', nc, '%.1fs' % dt, flush=True)
