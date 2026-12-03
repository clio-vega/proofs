# PROVE 2026-12-03 c1 — Q585 / (INV). PREDICTION, written by reading only, before any code (Step 0).

## Purbhoo's directions (0705.1184 §2.3 l.360-372, §3.1 l.539-616 of /tmp/purbhoo.txt)
- Orientation (E,N): unit vectors parallel to the nest's sides, at 150 deg. Four per nest: (u,w),(w,u),-(u,w),-(w,u).
  east=E, north=N, south=-N, west=-E. Migration direction = that vector, turned to point "right".
- Allowed: nest opens NE in (E,N) => north/east; else south/west. In every case the allowed direction vectors are the
  cone generators of the source nest (u_X or w_X), i.e. away from the corner.
- After migration: (E',N') = (E,N) rotated by <= 60 deg, and it must be an orientation of the target nest.
- Note (l.612-616): if rotated, east<->south and north<->west are mutually inverse; in single mosaics always rotated.

## Engine frames (LEAN c2): u_A 255, w_A 45; B = A rotated by -120 (u_B 135, w_B 285); C = A + 120 (u_C 15, w_C 165).
  Cones: A from 255 ccw to 45 (bisector 330), B 135->285 (bisector 210), C 15->165 (bisector 90).

## Match, case 1 (sjr.py: x in A -> B along w_A, back along u_B)
  Orientation (E,N)=(w_A,u_A)=(45,255) on A: send = east = w_A. Rotations of (45,255) within 60 deg that are B-orientations:
  only +60 -> (105,315) = (-w_B,-u_B). Opens SW, so south = -N' = u_B = 135. Inverse of east is SOUTH = u_B.  [OK]
  With (E,N)=(u_A,w_A): send = north; +60 gives (315,105) = (-u_B,-w_B); inverse of north is WEST = -E' = u_B. Same vector.
## Match, case 2 (the chain's (INV), tc.py): C-flock orientation -(u_C,w_C) = (195,345), dir S = -N = w_C = 165 (readout).
  +60 -> (255,45) = (u_A,w_A), the unique A-orientation within 60 deg. Inverse of south is EAST = E' = u_A = 255. sendC uses u_A. [OK]
## So the 90 deg = cone angle 150 - orientation rotation 60: return = forward rotated by +90 (u_B = w_A+90, u_A = w_C+90).
## Pre-registered (DREAM 12-02 c2) {east,south} -> {-w_A, u_B}: HALF RIGHT. East is w_A (the FORWARD send), not -w_A;
  south is u_B. -w_A (literal time reverse) is not a Purbhoo direction from B at all (225 is interior to B's cone, not a side).
  The trap (brief Step 0.3) was real: the match only works in the post-migration frame (E',N').
## Consequence: the Note settles the FRAME question only. Purbhoo's proof of Thm 2 (l.791) is one sentence:
  "It is clear that the journey of each rhombus is invertible, and the inverse journey is just migration to the original nest."
  => single-journey reversibility (SJR) along d* = d+90 is ASSERTED. It is today's proof target.

## Predictions for code (before running it)
- P1 (0.8): every forward step in reachable journeys (all sends of the census, dir w_A A->B, and dir u_A A->C, dir w_C C->A)
  is undone by ONE step of the engine at the new position with direction d+90 (same hexagon, inverse rotation).
- P2 (0.7): same with direction -d (literal step reversal).
- P3 (0.6): every forward step's displacement (centroid of rhombus) lies in the closed quadrant [d-90, d].
  Reason: then the reverse displacement lies in [d+90, d+180] = common weak-right half of both d+90 and -d.
- P4 (0.7): no intermediate position of a forward journey is admissibly packed in the SOURCE nest (else reverse stops early).
- Lesion: direction d-90 (= w_B-like) must fail step-reversal on a non-void set.

## Addendum before code (still reading only), 1203 c1
- Orientation arithmetic for A->C (send u_A): (u_A,w_A)=(255,45) rotated -60 -> (195,345) = -(u_C,w_C); east->south = -N' = 165 = w_C
  = d_C - 90. So the return is d+90 for B-type sends and d-90 for C-type (chirality flips with the sign of the 60 rotation).
  Consistent with tc.py: readout C->A along w_C, inverse A->C along u_A; rho (-120) maps that pair to (w_A, u_B).
- Lifted coordinates (localenum.py): d_B = phi(L1(0,1)) 45 deg; d*_B = u_B = 135 = phi(L0(-1,1)); d_C = -phi(L0(0,1)) 255;
  d*_C = w_C = 165 = phi(L1(-1,0)).
- Plan (finite lemma REV, board-free, extends Q597 claimU): for each good forward config G (T in {B,C}), image G', rhombus R':
  (R-a) G' passes the x-rule for d*_T; (R-b) the engine's rotation for G' under d*_T inverts G's;
  (R-c) every d*_T-xrule hexagon X at R' compatible with G' equals G' (so the reverse step has a UNIQUE candidate; no tie-break);
  (R-d) if R' is in nest-A class v=(0,1), one of its A-back edges E_u, E_w is interior to G' (with Lemma N => no early stop).
  Predicted (0.6) all four hold for d*; (0.5) for -d as well; lesion d-90 (B) / d+90 (C) fails (R-a) or (R-c) somewhere.

## RESULTS (1203 c1)
- revcheck.py (board-free, exhaustive over the 24 good forward configs of the Q597 table):
  d* (B: u_B, C: w_C): R-a 24/24, R-b 24/24, R-c alone 12/24 (other locally-compatible candidates exist!), R-c + engine
  tie-break 24/24. -d: same counts (24/24 with tie-break; unique alone on the complementary 12). Lesion d-/+90: 0/24.
  Lesion w_B: 4/12 pass, 8/12 fail (non-void). R-d: 12/12 A-class images have an A-back edge interior to G'.
  => P1 HELD only with the tie-break (prediction said "one step", it did not foresee the tie-break being load-bearing).
  P2 held likewise. P3 (quadrant) held on boards (B steps at -90..0, C steps at 0..90). P4 held (0 early stops).
- boardcheck.py 3: B 8/8, C 8/8, readout 80/80 E2E and stepwise; tie-break used in 17/44, 10/35, 70/381 reverse steps.
- equiv.py 4: rho(-120) equivariance 80/80 readout journeys; frames 20/20; lesion +120 frames 0/20.
- boardcheck.py 4: B 103/103, C 103/103, readout 1088/1088 (E2E and stepwise); early stops 0; P4 never; lesions 0; MOS 1088/1088;
  tie-break used in 238/676, 136/562, 999/5857 reverse steps. equiv.py 5: 554/554, frames 134/134, lesion 0/134.
- boardcheck.py 5: still running at session end -> bc5.out.
