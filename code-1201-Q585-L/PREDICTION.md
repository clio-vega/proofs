# PROVE 2026-12-01 c1 predictions (written before each run)
## P0 (iota translation constant), before iota_const.py
Claim: frame on B is s*sigma(E_B,N_B); induced frame on C is -s*sigma(E_C,N_C); iota(b)=K-b in standard coords,
K=(W-1,H-1) rectangle of the boundary data. Then fin-start = -s*sigma(K) + o_{-s} - o_s, o_1=0, o_{-1}=(-1,-1):
 s=+1: -(sigma K) - (1,1) ;  s=-1: sigma K + (1,1).  P(matches all 134 in engine) = 0.8
 (risk: W/H assignment of the rectangle, or frames of type not in my list).
RESULT P0: 134/134 dx constant; 134/134 equal predicted constant with W=k0 (=d side); control W=k1 matches only 44/134.
 Frame types seen: B '-id' -> C '+id' 134/134 (the proof predicts negation of type, always).

## P1-P4 (swap1.py): base mosaic = M_i (after x_1..x_{i-1}); x = its eastmost domino top, y = eastmost single.
tau(r) = solo landing from base. q1 = rightmost unmatched 1 of T_base ignoring x's 2; q0 = rightmost unmatched 1 of T_base.
P1: tau(y) in {tau(x), q1} always.                                   p=0.5
P2: tau(y)==tau(x)  <=>  q0 != q1.                                   p=0.95 (c2 data, re-indexed)
P3: tau(y)!=tau(x) => tau(y)==q1.                                    p=0.5
P4: tau(y)!=tau(x) => board after pair equal in both orders.        p=0.95 (c2 108/108)
RESULT P1-P4 size<=5: P1 108/108, P2 108/108, P3 67/67 (and ty==q0 67/67), P4 67/67; contested 41, same board 0/41.
## P5 (swap1.py 6 6, size-6-only out of sample), written before the run
Dichotomy D: tau(y) in {tau(x), q0} : p=0.85.  Lesion L1: tau(y) in {tau(x), LEFTmost unmatched 1}: must fail on some
non-contested case (p of failing=0.9; vacuous if every non-contested case has a single unmatched 1 — report that count).
RESULT P5 (size 6 only, 337 swaps, 109 contested): D 337/337; P1 337/337; P2 337/337; Comm(nc same board) 228/228;
 contested same board 0/109. Lesion L1 (leftmost unmatched): 20/228, exactly the 20 nc cases with one unmatched 1
 (208 have >=2) => lesion fails on 208/208 informative cases.
