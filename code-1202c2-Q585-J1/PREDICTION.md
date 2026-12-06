# PROVE 2026-12-02 c2 — [J_A^1] board->g dictionary. Written BEFORE any code (08:06 UTC).

## The dictionary (from Purbhoo 0705.1184 §5.1, Prop 5.1/5.2, rotated by rho^{-1}: B->A, C->B)
Prop 5.2 reads the mosaic through a readout of ANOTHER nest's flock (Prop 5.1: alpha migrated A->B) and says a single
rhombus moving B->C changes that readout by one Schützenberger slide. Rotating so the single rhombus moves A->B (our send),
the readout is the C-flock migrated INTO NEST A. So:
  g(M) := readout of M obtained by migrating the C flock (unique flock, some orientation) into nest A, recorded at the
          packed nest-A positions (i,j) in A's own (u,w) frame -- the SAME frame as the remaining nest cells nu.
  Then nu (remaining nest) is the inner shape and g is a semistandard tableau on theta/nu (switching picture, BSS).
Physical tiles are NOT the dictionary: in a journey the hexagon holds exactly one rhombus, so the C-flock rhombi never move
during an A-send (static); the slide must live on a readout (as the 11-13 dead end H1-naive-local-lemma already said).

## Predictions
- D0 (0.6): for at least one (orientation sgn, direction) of the C flock, migration lands in nest A for every board in the
  census, and nu ∪ supp(g) is a straight shape theta with g semistandard on theta/nu (rows i, columns j as in nest frame,
  up to the transpose question which I record rather than guess).
- J1 (0.5): for every reachable board M (all levels, all valid sending orders, sizes <=5), and every sent corner c,
    g(M_c) = forward Schützenberger slide of g(M) into the inner corner c  (semistandard slide; tie -> the vertical
    neighbour moves, in whichever of the two conventions D0 fixes).
  i.e. one A-send = one slide, vacated cell e(M,c) = theta(M) \ theta(M_c).
- J2 (0.4, conditional on J1): the vacated cells, labelled by send value, form V_P on theta/kappa with V_P = S_P up to one
  fixed rigid frame map per board (translation/transpose), i.e. the vacated cell IS the landing in another frame.
- Lesions: (L1) slide into the WRONG corner (another inner corner of nu) must fail on every informative case (nu with >=2
  corners); (L2) the "no-op" lesion g(M_c) = g(M) restricted must fail whenever the slide is non-trivial (tabulate how
  often the true slide is trivial FIRST, so the lesion is not void).
- If D0 fails for every orientation/direction, try the B... no: B is the send target. Record failure, then try the readout
  of C migrated to B AFTER the sends (Purbhoo literal) and stop at 20 min total for Step 0.

## RESULT size<=4 (08:07; earlier "08:15" was a typo): D0 36/36 semistd + theta straight (orientation -1, direction S; row j, column i).
J1 132/132 sends. L1 wrong corner 0/52 informative; L2 no-op 0/132; trivial slides 0 (every send moves g).
PRE-REGISTERED before running sizes <=5 and size 6 only: J1 100%, D0 100%, L1 0, L2 0 (0.85 each).

## Proof route found (08:12), BEFORE the inv/tc runs. Predictions:
- ARR (0.8): the C->A readout lands the C rhombi in INCREASING standard order of g (std: equal values left to right, i.e.
  increasing i).
- INV (0.8): from M^g (board after the readout), sending the g-cells A->C (engine send, direction u_A) one at a time in
  DECREASING standard order of g returns exactly M (same tiling).
- TC (0.75): tiling(M_c^g) == tiling(send_B(e) M^g) where e = vacated cell of the slide of g into c, and the B-landing
  of c from M equals the B-landing of e from M^g.  (Derivation: MC for non-adjacent C/B pairs, SW col/row for adjacent.)
## tc.py size<=4: ARR 132/132, INV 132/132, TC tiling 132/132, TC landing 132/132, J1 132/132. Pre-registered for <=5: all 100%.

## Second reduction (08:25), before rigid.py: [J_A] at M <= J1 + (RIG): on M^g (nest C EMPTY), the B-landing of an
A-cell e depends only on e (any time, any order), via a fixed injective map psi. Reason: a mosaic with an empty nest is
determined by the other two nest shapes (Purbhoo bijection, c^lam_{mu,0}=delta), and the B-shape is a complement of the A-shape.
- RIG (0.75): landing(e) constant over all sampled orders from M^g (random linear extensions of theta, 30 per board).
- PSI (0.5): psi(i,j) = K - (i,j)?? or a translation; record which. (No guess on which.)
## j1.py <=5: D0 382/382, J1 1716/1716, L1 0/762, L2 0/1716, trivial 0. PASS as pre-registered.
## rigid.py <=4 (08:30): C empty in M^g 14/14; RIG 238/238 cells constant over 30 random orders; psi = point reflection
   K - e in (A-frame -> B nest frame) 14/14 boards; translation 0/14. (PSI had no guess.)
## J2 pre-registration (before j2.py): with V_P := vacated cells of the iterated slides (inward switching of P through
   std g), S_P (peel boxes, crys frame) = V_P + t for ONE translation t per level, 100% (0.8). Lesion: transpose+translation
   fails whenever nu-shape informative.
## j2.py <=4: S_P = V_P + t 36/36, one t per level 14/14, transpose lesion 0/36. Pre-registered <=5: 100% / 0.

## REFL pre-registration (before refl.py). phi o R' = conj o phi with R'(P)=(P2+P3,-P3,P0+P1,-P1). Let T = protk(R'(.),k)+t
fixing X_A and swapping u_A<->w_A. Prediction (0.7): (E) for every census board b (<=4) and every nest-A corner x:
T(b.(x->B)) == T(b).(x^T->C) as tilings (x^T=(j,i)), and symmetrically for ->C; (F) T(b) is accepted by the engine
(journeys terminate). If E holds, SW-row on b <=> SW-col on T(b).
## Results (08:30): tc.py <=5: ARR 1716/1716, INV 1716/1716, TC tiling 1716/1716, TC landing 1716/1716 (PASS as pre-registered).
## rigid.py <=5: C empty 84/84, RIG 1700/1700 cells (20 orders), psi=K-e 84/84, translation 0/84.
## j2.py <=5: S_P = V_P + t 382/382, one t per level 108/108, transpose lesion 0/382. PASS.
## refl.py <=4 (+ random 4-move walks): E 436/436 (tiling), landing nest swapped 436/436, cell transposed 436/436; T = Sigma (k=5). PASS.
## Proof status: Thm c2one PROVED (MC + SW + SW-row via Sigma); RIG proved citing Purbhoo Lemma 2.6; [J_A] proved modulo INV (computed).
## sjr.py <=4 (census + random 3-move walks, n=100 sends x->B): return b->A restores L along u_B 100/100 AND along -w_A (exact time reverse) 100/100; w_B 0/100; -u_B, -w_B stuck 100/100. => INV splits: (R1) time-reversal of a journey (direction -d) + (R2) u_B and -w_A journeys coincide.
