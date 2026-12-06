"""Check  W_{i,j}(B) = W_{i,j}(A) - [r_j=i] + [r_{j+1}=i+1]  and that it equals Iwao's
   path rule  W -> W-1 at nonzero W on the path, +1 at the upper neighbour."""
from collections import Counter
from udkp import *
from report import allslides
from census import corner_rows
st = Counter()
for A, B, b, path in allslides(6, 4):
    d = len(A.outer)+3; N = A.maxent()+2
    cr = corner_rows(A, path); r = [x[0] for x in cr] + [cr[-1][0]]*3
    WA = W_mat(A, d, N); WB = W_mat(B, d, N)
    for i in range(1, d+1):
        for j in range(0, N):
            mine = WA[i-1][j] - (1 if r[j] == i else 0) + (1 if r[j+1] == i+1 else 0)
            iwao = (WA[i-1][j]
                    - (1 if (r[j] == i   and WA[i-1][j] != 0) else 0)
                    + (1 if (r[j] == i+1 and WA[i][j]   != 0) else 0))
            st['mine_ok' if mine == WB[i-1][j] else 'mine_BAD'] += 1
            st['iwao_ok' if iwao == WB[i-1][j] else 'iwao_BAD'] += 1
print(dict(st))
