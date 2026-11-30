# PROVE 2026-11-30 c2 predictions (written before each run)

## Step 0 (acm_rho.py) — written before first run
- rho(R_ii(P)) == kappa(P): 449/449 (= K1, since ACM eq.(bullet) gives rho = hw o bullet on LR tableaux).
- rho (RSK dual-equivalence mechanism) == hw o revrot (bracket mechanism): 449/449.
- controls bullet-alone, e-alone, rho(other mosaic): ~0.
RESULT: 449/449, 449/449, unique 449/449; controls 4/449, 2/449, 0/449. All as predicted.

## (b) two-row anatomy (anat2.py) — written before first run
Two-row alpha=(a,b). X = domino tops, Ysg = singles, W = domino bottoms. Run A = X Ysg W (R_ii), run B = Ysg X W (kappa order).
Landing sets xA,yA,wA,xB,yB,wB in B's (E',N') frame.
- P1 (union of first two strips equal, xA|yA == xB|yB, hence wA == wB): 55%.
- P2 (wB subset of yA|wA, i.e. 1's of Y are 1's of T): 100% (necessary for K1).
- P3 (yA == yB, the singles land in the same cells in both runs): 30%.
- P4 (xA subset xB|yB): 100% (necessary for K1).
RESULT anat2 size<=5: n=84, K1 84/84, P1 23/84 (pred 55%: wrong), P2 84/84, P3 23/84, P4 84/84. Mismatch examples all a=2,b=1 with
xB=wA, yB=xA, wB=yA (cyclic). 
## anat2b (overlap matrix) — before run
- prediction: the 3x3 matrix |S_B ∩ S'_A| is not always a permutation pattern; for b>=2 mixtures occur. 
- prediction: wB ⊆ yA ∪ wA always (P2 again), and wB ∩ xA = ∅.
RESULT anat2b size<=5: wB∩xA=∅ 84/84; matrices mix for b=2 (e.g. (3,2): xB meets xA and wA).

## step2.py — single-rhombus commutation, two-row alpha (before run)
R_k (k = number of singles labelled 1), strip order Yhi X y Ylo' W (y = eastmost single labelled 1 in R_k).
Step k -> k-1 swaps X and y. Z(R_{k-1}) = f Z(R_k) expected 100% (already computed 342/342 overall).
- Q1 tiling equal right after {X,y} in both orders: 40%.
- Q2 landing set of X∪y equal in both orders: 70%.
- Q3 all later landings (Ylo', W) identical: 70%.
- Q4 landing_k(y) == rightmost unmatched 1 of Z(R_k): 70%.
- Q5 the flipped cell (Z(R_{k-1}) minus Z(R_k) on 2's) == landing_k(y): 70%.
RESULT step2 size<=5: 154 steps, Z(fR)=fZ(R) 154/154; Q1=Q2=Q3=Q4=53/154 (all coincide: when the tiling after {X,y} agrees
everything is local; otherwise every later landing moves). Predictions 40/70/70/70% — Q2-Q4 too high.

## mono.py (before run), two-row alpha, size<=6 incl. out-of-sample max=6
F_k = new B-cells after sending Yhi(j)·X (j=a-b-k), = 2-cells of Z(R_k).
- M  (F_k ⊂ F_{k-1}, monotone growth): 85%.
- C  (F_k == xA ∪ {j rightmost unmatched 1's of T}): 100% (equivalent to the computed chain Z(fR)=fZ(R)).
- K1' (kappa == rho(R_iii), R_iii = R_A(-,W) to nest C): 100% if G1 and K1 both hold (frame check).
RESULT mono size<=6 (min 1): M 708/708 (pred 85%: under-confident), C 1025/1025, K1' 317/317.
=> Reduction (proved in tex): K1(l=2) <= Lemma (L): shape(y·X) = shape(X) ∪ {rightmost unmatched 1 of T}.

## walk.py (before run): G_i = shape(x_1..x_i · y · x_{i+1}..x_b), i=0..b (x's east to west).
- W1: G_i = xA ∪ {q_i}, q_i a 1-cell of T: 100%.
- W2: q_b = rightmost 1 of T (reading order): 100% (follows from std(T)=reversed arrival).
- W3: as i decreases, q_i moves weakly left in reading order among T's 1-cells: 90%.
- W4: q_{i-1} != q_i iff q_i is matched (to some 2 of T): 60%  (bracket-skipping picture).
RESULT walk size<=6: W1 758/758, W2 313/313, W3 445/445, W4 376/445 (inexact), G0=rightmost unmatched 313/313.
## H (before run): q_i = rightmost unmatched 1 of T's reading word restricted to {1-cells} ∪ {landings of x_{i+1..b} in run A}.
Prediction: 100% (fits all 5 printed examples by hand). Control: restricted to x_{1..i} instead: expect << 100%.
RESULT walkH size<=6: H 758/758; control (2's of x_1..x_i) 412/758; y itself lands at q 608/758 (so it is the SET, not y).
## window.py (before run): all alpha, all peeling orders (lin_ext), sizes<=5. Swap sending positions k,k+1 (valid iff
both orders are peeling orders). D = set of landing indices whose cell differs.
- WIN: D ⊆ {k, k+1, k+2} (0-based landing indices k,k+1 swapped plus one neighbour): 90%.
- SWAP2: landing sequences differ by a transposition of two consecutive indices: 60%.
- D empty never happens unless the two cells land identically swapped (i.e. D={k,k+1}): just record.
RESULT window size<=5: 480 adjacent swaps; consecutive transposition 459/480 (rel (0,1) 216, (1,2) 243); 4-window (1,2,3,4) 19;
(1,3) 2; same overall cell set 480/480. WIN pred 90% -> 95.6%; SWAP2 pred 60% -> 95.6%. Elementary-move locality FALSE on 21.
## wake.py (before run): swap x_i y <-> y x_i from the common mosaic M_i (after x_1..x_{i-1}); two-row alpha, size<=5.
wake(r) = set of tile vertex-sets removed while r journeys ALONE from M_i (excluding r's own rhombus copies).
- K: tiling after the pair equal in both orders  <=>  wakes disjoint: 80%.
- J: q moves (H changes) => wakes intersect: 95%.
RESULT wake size<=5: K 108/108 (67 disjoint, 41 intersect). Pred 80% -> exact.
## wake2.py (before run), intersecting swaps only:
- PS: the pair {x_i,y} lands on the same 2 cells in both orders (identities swapped or not): 50%.
- QM: q moves (G_{i-1} != G_i)  ==> intersect: 100% (from K, since disjoint => everything after same).
- QM<=>intersect: 50%.
RESULT wake2 size<=5: q moves <=> wakes intersect 108/108 (41/41 intersecting); in intersecting swaps the pair's landing set
always changes (0/41 same). PS pred 50% -> 0%. QM<=>I pred 50% -> 100%.
## out-of-sample (before run): wake2 on size-6 cells only: K and QM<=>I both 100%.
RESULT wake2 size-6 only: QM<=>I 337/337 (109 intersect), pair set changes 0/109 same.
trace_small: crossing mosaic (T=121): solo x and solo y land on the SAME box (-2,-2), shared wake 11 tiles;
non-crossing (T=211): solo targets differ, wakes disjoint.
## solo.py (before run): swaps x_i y from M_i, size<=6.
- SC: wakes intersect <=> solo targets equal: 90%.
- SC2: when solo targets are equal, the first-sent rhombus lands on that box (in both orders): 90%.
RESULT solo size<=6: SC 445/445 (150 collisions), SC2 150/150. Both predictions (90%) under-confident.
## jump.py (before run), contests only, size<=6:
- J1: order y x_i (y wins): displaced x_i lands on q_{i-1}: 60%.
- J2: order x_i y (x_i wins): displaced y lands on q_i: 60%.
RESULT jump size<=6: 150 contests; J2 (x_i wins, displaced y -> q_i) 150/150; J1 (y wins, displaced x_i -> q_{i-1}) 94/150 (81 are b=1).
