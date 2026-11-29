"""Calibrate the sign of h(a,b) = s*a (h=0 on side A, positive into T_n) from real census boards, independently of
the local check: s*a must be constant on nest-A rhombus images and >= that constant on every tile vertex."""
import sys
exec(open('/home/clio/projects/proofs/code-1128c2-Q585-SW/swfull.py').read().split("if __name__")[0])
def P2(P): return (P[0]+P[2], P[1]+P[3])
res = Counter(); nb = 0
for key, b0 in census():
    for b, dirs in closure(b0):
        A = {P2(P)[0] for t in b.nest[0]['pos'].values() for P in b.tiles[t][1]}
        allv = [P2(P)[0] for t in b.tiles for P in b.tiles[t][1]]
        if len(A) != 1: res['nest-A image not on one a-line'] += 1; continue
        a0 = A.pop()
        res[('s=+1 ok', all(a >= a0 for a in allv)), ('s=-1 ok', all(a <= a0 for a in allv))] += 1
        nb += 1
        if nb >= 40: break
    if nb >= 40: break
for k, v in res.items(): print(v, k)
