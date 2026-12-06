# PROVE 2026-12-02 c1 — predictions written BEFORE any code

## Step 0: phi-bar in our language (Azenhas 1808.06095, def:operator l.984, lem:1 l.1702, read in full)
- phi_i acts on (Y_mu, T): ADDS cell (i, mu_i+1) to the inner shape (specified), bumps T's entry there, Schensted-row-inserts
  it into row i+1, ..., and ADDS one cell to the OUTER shape (derived). Shape changes (lambda+e_t)/(mu+e_i). Content of T unchanged.
- Our "send": a nest cell r (inner shape) migrates OUT and lands at a cell tau_r of the fixed region S. Region S and its
  content are fixed; landings are the cells of S. So a send is a forward jdt-type move (inner cell specified, outer endpoint
  derived), with S = the vacated outer region (BSS switching picture), NOT an insertion (inner GROWTH).
- Literal phi-bar on T's values: a bumped 2 inserted in the next row bumps the leftmost entry > 2; there is none in a {1,2}
  tableau, so it always appends at the end of the next row = a NEW cell outside S. Our order-B change keeps S fixed.
  PREDICTION (0.85): phi-bar on the 1/2 tableau T does NOT reproduce 1,0,2 (it cannot land on an existing cell q0).
- What lem:1 can still give: the GEOMETRY of the two endpoints (order-dependent: (a) second box strictly right/weakly above,
  (b) weakly left/strictly below). That is a constraint, not a rule. PREDICTION (0.6): the order-A pair (tau_x, q1) and order-B
  pair (tau_x, q0) satisfy the jdt analogue (Fulton slide lemma): q0 earlier in reading order than tau_x, q1 later.
  (This is already known: c1 Cor sw(ii), q0 precedes tau_x. So it is not a test.)

## The replacement rule I expect (written before code)
- Haiman dual equivalence: jdt (= switching = migration, Purbhoo Cor 3.4) commutes with ELEMENTARY DUAL EQUIVALENCES of the
  inner standard tableau. Orders A and B are two standard sending orders that differ by swapping the first two sent cells
  (x1, y). Let S_A, S_B be the STANDARD landing tableaux on S (cell -> send index).
- PREDICTION H (0.6): S_B = d(S_A) where d is the elementary dual equivalence acting on values {1,2,3} (the triple
  x1/y, y/x1, third-sent), as Haiman's D_2 on reading words: if the 3rd value lies between 1 and 2 in the reading word,
  swap 1,2... i.e. compute d on the reading word of S_A, compare to S_B. Contested <=> d nontrivial (third letter moves).
- Lesion: plain transposition s_1 (swap the labels 1,2 in S_A without moving anything) must FAIL on the contested cases
  (that is exactly "first wins" with no displacement) and pass on uncontested.
- Control: uncontested cases: S_B = s_1(S_A) (labels swap, cells fixed).

## RESULTS so far (size <= 5) and pre-registration for size 6 (written before the size-6 run)
- Step 1 (by hand + code): the witness region S is three pairwise incomparable cells (-3,-1),(-2,-2),(-1,-3).
  Literal phi-bar cannot land on an existing cell (see above): phi-bar FAILS as a rule, as predicted. Its lem:1 geometry
  is only a constraint. Recorded; not re-litigated.
- First Haiman test with send-index values and a SINGLE d_2: 28/41 contested, 56/67 uncontested. Mistake diagnosed:
  (i) values must be REVERSED (first sent = largest, T1 "decreasing standard order"), (ii) orders A,B on the nest are
  NOT always one elementary dual equivalence apart (chain length 1 or 3 on the nest SYT), so one must transport the
  whole nest chain.
- Corrected test (haiman.py): frame R=r, C=c ("(1,1,0)"): every landing SYT standard; H holds 41/41 contested,
  67/67 uncontested. Wrong frame (-1,1,0): 21/32 and 45/56 (lesion non-void). Plain-swap lesion s_1: 0/41 contested.
- PRE-REGISTERED, size 6 only (haiman.py 6 6): H in frame (1,1,0) holds 109/109 contested and 228/228 uncontested (0.9).
  Plain transposition lesion (apply s_i chain instead of d_i chain) fails on all contested (0.9).

## Size-6 result (pre-registered above): H holds 109/109 contested, 228/228 uncontested in frame (1,1,0). PASS.
(The pre-registered "s_i-chain lesion" was not run as a chain; the single-s_1 lesion is 0/41 contested at <=5.)

## NEW pre-registration (written before f2f1.py): the semistandard form
P_B = std(Z), Z = row0 1^{a'-1} 3, row1 2^b, and Z = f_2 f_1 Y (Y Yamanouchi). P_R = std(Y). If migration = jdt switching
and jdt commutes with standardisation and with crystal operators, then the order-B readout with labels rest->1, X->2, y->3
is W_B = f_2 f_1 T (crys.py f, same reading word). Consequences:
- C1 (0.9): W_B == f(f(T,1),2) on every level, all cases (<=5: 108, size 6: 337).
- C2 (0.9): contested <=> q0 precedes tau_x in reading order (then T' = T with tau_x 2->1, q0 1->2 = (Sw-c));
  uncontested <=> q0 follows tau_x (then f_2 recolours q0 itself, T' = T: X lands on x_A, the uncontested (Sw)).
- Lesions: (L1) W_B == f(f(T,1),2) with f_1 replaced by "leftmost unmatched 1 -> 2": must fail on informative cases;
  (L2) e-version: W_B == T with tau_x->3 only (pure "y takes tau_x, nothing else moves"): must fail on all contested.
## size 6 f2f1: C1 109/109 228/228; C2 109/109 0/228; L1 0/86 0/208; L2 0/109 0/228. PASS as pre-registered.

## allorders.py pre-registration (before first run): over EVERY SYT P of the remaining nest at every level, sizes<=5:
R1 standard 100%, R2 rect(S_P)==P 100%, R3 one shape-evolution per level 100%; transpose lesion fails except symmetric nu (0.85).
- allorders.py first run (<=4): R1 36/36, R3 14/14, 'R2' 0/36 and 'lesion' 36/36 -- my jdt_rect keys cells (c,r), so the
  'transpose' WAS the natural identification nest (i,j)<->(c=i,r=j). Relabelled; new lesion: rect(S_P)==P_R for P!=P_R.
  Re-registered: R2 100% at <=5 and size 6; lesion 0 on all informative.
- allorders.py <=5 (relabelled): R1 382/382, R2 382/382, R3 108/108, lesion 0/274. Size 6 launched (pre-registered above: 100%/100%/100%/0).
- allorders size 6: R1 1747/1747, R2 1747/1747, R3 337/337, lesion 0/1410. PASS as pre-registered.
