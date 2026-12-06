"""Is the equivalence  udKP(all i, at j)  <=>  r_{j+1} = r_j + [W_{r_j,j}=0]  TIGHT?
Test on the tie-break-lesioned slides, where udKP is known to fail: does the
propagation rule fail at exactly the same j?"""
from collections import Counter
from udkp import *
from report import allslides
from witness import slide_tieright
from census import corner_rows

st = Counter()
for A, B, b, path in allslides(5, 4):
    if not A.e: continue
    Bt, pt, nt = slide_tieright(A, b)
    if not nt: continue
    st['tie_slides'] += 1
    d = len(A.outer)+2; N = A.maxent()
    cr = corner_rows(A, pt)                 # corner rows of the LESIONED path
    W = W_mat(A, d, N)
    for j in range(N):
        udkp_j = all(udkp_at(A, Bt, i, j)[0] == udkp_at(A, Bt, i, j)[1]
                     for i in range(1, d+1))
        rj = cr[j][0]
        prop_j = (cr[j+1][0] == rj + (1 if W[rj-1][j] == 0 else 0))
        st['agree' if udkp_j == prop_j else 'DISAGREE'] += 1
        st['both_fail' if (not udkp_j and not prop_j) else
           ('both_hold' if (udkp_j and prop_j) else 'split')] += 1
print('lesioned (tie->right) slides with a real tie:', st['tie_slides'])
print('j-levels where udKP-at-j and the propagation rule AGREE:', st['agree'],
      ' DISAGREE:', st['DISAGREE'])
print('   both hold:', st['both_hold'], '  both fail:', st['both_fail'], '  split:', st['split'])
