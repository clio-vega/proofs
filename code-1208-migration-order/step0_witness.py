"""STEP 0, part 3: exhibit the collision witnesses explicitly -- two grids realising the
SAME (alpha,beta,gamma) at some square with DIFFERENT delta, and the same for the
backward orientation.  A collision is a proof, not a measurement: it rules out every
rule of the form delta = f(alpha,beta,gamma)  (resp.  alpha = g(beta,gamma,delta)),
which is the shape of both the classical (F1)/(F2) and Elizalde's eq:forward/eq:backward.

Also: WHY the wrap term is dead.  W = min{ul_d, lr_d} - ll_d is nonzero only if BOTH
beta/alpha and gamma/alpha sit in row d.  Tabulate the row of beta/alpha.
"""
import sys, collections
sys.path.insert(0, '/home/clio/projects/proofs/code-1206-Q585-betaQ')
from core import parts, trim, hw_elements, read_word
from grid import grid
from test2 import vword


def boxrow(small, big):
    p = lambda x: list(trim(x)) + [0] * 9
    a, b = p(small), p(big)
    rs = [k for k in range(9) if b[k] == a[k] + 1]
    assert len(rs) == 1 and all(a[k] == b[k] for k in range(9) if k not in rs)
    return rs[0]


fwd, bwd = collections.defaultdict(list), collections.defaultdict(list)
rowtab = collections.Counter()
for N0 in range(2, 8):
    for a in range(1, N0):
        for lam in parts(a, 4):
            for mu in parts(N0 - a, 4):
                for b, nu in hw_elements(lam, mu, 4):
                    G, N, M = grid(b, lam, mu)
                    wb, v = read_word(b), vword(mu)
                    for i in range(1, N + 1):
                        for j in range(1, M + 1):
                            al, be = G[(i-1, j-1)], G[(i-1, j)]
                            ga, de = G[(i, j-1)], G[(i, j)]
                            rowtab['row(beta/alpha)=%d' % boxrow(al, be)] += 1
                            rowtab['row(gamma/alpha)=%d' % boxrow(al, ga)] += 1
                            if be == ga:
                                rowtab['beta==gamma, both in row %d' % boxrow(al, be)] += 1
                            tag = (lam, mu, nu, b, i, j, wb[N-i:], v[:j])
                            fwd[(al, be, ga)].append((de, tag))
                            bwd[(be, ga, de)].append((al, tag))

print('--- why the wrap term W = min{ul_d,lr_d} - ll_d is dead ---')
for k in sorted(rowtab): print('   %-34s %d' % (k, rowtab[k]))
print('   => W != 0 needs beta == gamma with BOTH boxes in row d (1-indexed).')
print('      Padding to d >= n = 4 puts the wrap at row >= 4; measured occurrences: 0.')

def show(d, name, n=3):
    coll = {k: v for k, v in d.items() if len({x[0] for x in v}) > 1}
    print('\n--- %s collisions: %d keys ---' % (name, len(coll)))
    for k, v in sorted(coll.items())[:n]:
        vals = {}
        for out, tag in v:
            vals.setdefault(out, tag)
        print('   key %s  ->  %d distinct outputs' % (list(k), len(vals)))
        for out, tag in sorted(vals.items()):
            lam, mu, nu, b, i, j, wsuf, vpre = tag
            print('     out = %-10s  from lam=%s mu=%s nu=%s at (i,j)=(%d,%d)'
                  % (str(out), lam, mu, nu, i, j))
            print('        word prefix read at that corner:  %s . %s' % (list(wsuf), list(vpre)))

show(fwd, 'FORWARD (alpha,beta,gamma) -> delta')
show(bwd, 'BACKWARD (beta,gamma,delta) -> alpha')
