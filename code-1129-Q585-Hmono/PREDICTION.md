# PREDICTION — PROVE 2026-11-29 c1, written before any run (Q585 (H-mono))

Idea: (H-mono) is a per-step statement. F on a tile is psi of the Z^4 lifts, h is a linear functional on the psi-plane,
and Board.step's effect on S = R u fan(v*) is determined by S and d alone (k choice uses only R's tiles and d).
So (H-mono) per step is a property of the 24 good local configurations of Lemma fan (T, allowed u, filling at v*),
up to translation. A finite exhaustive check, board-free.

Coordinates: Z[w6], (a,b)=a+b w. D=D_A=(0,1). u1=(1,-1), u2=(1,0). h(a,b)= s*a, sign s fixed globally
(forward into T_n positive). Prediction for s: to be determined from a real board (not from the local check).

P1 (local, allowed, v*): (ii) region min h >= old gash min h, and (i) new gash min h >= old gash min h:
    24/24 configurations (12 A-class, 6 B (1,-1), 6 C (1,0)).
P2 (by hand): for a class-(1,-1) gash the v* side is the +D side; for class (1,0) it is the -D side.
P3 lesion, wrong corner (the non-v* fan, region on the other side of the gash line):
    A-class: 3/3 fillings fail (ii) (region entirely below).
    class (1,-1) [T=B] and (1,0) [T=C]: exactly 1 of 3 fillings fails (ii): the parallelogram whose short side is
    -u2 (resp. -u1), its partner triangle one band lower. The type-b (tst) filling passes on both sides.
P4 lesion, forbidden class (T=B with u=+-(1,0), T=C with u=+-(1,-1)), at the corner fanenum calls v*:
    some filling fails (ii); I guess 1 of 3 per u.
P5 journeys: h along the 5 longest size-5 journeys is non-decreasing (min gash height), and steps with
    unchanged min are type-b or non-A-class steps.

## Results (appended after runs, 05:00 UTC)
P1 24/24. P2 confirmed (B (1,-1): +D side; C (1,0): -D side; A class: h+ side for both targets).
P3 confirmed exactly: A-class wrong corner 6/6 fail per target; B (1,-1) wrong corner fails only 'stt' (2/6); C (1,0) only 'tts' (2/6).
P4 confirmed: forbidden u at the fanenum-good corner fails 2/6 (one filling per sign), x-fail corner 0/6.
hsign.py: s=+1 on 40/40 boards with nonempty nest A.

## Post-hoc (NOT predicted; found while cold-reading Cor. lbranch, 05:05 UTC)
Second potential k_B=a+b (B), k_C=-b (C): per-step monotone on all 24 good configs (klocal.out). Lesions live
(other corner 8/12 fail, forbidden u 4/24 fail). Recorded as post-hoc: the prediction was not written before the run.

## (Br) prediction, written 05:20 UTC after the hand proof of (Br-R) and BEFORE brslot.py ran
For (SW) pairs, x's first C-arm step (from H[f+1]) is never the S1 case (type a, midpoint shift -D); for non-SW corners it may be.
Result (states 0-30): SW 0/104 S1 (94 S2, 10 S3); other corners 280/428 S1. Live control.
Full run: SW 0/987 S1 (848 S2, 139 S3); other 2704/3093 S1.

## (Arm) reduction prediction, 05:15 UTC before armred.py: (i) W_L == W_R as tilings 987/987.
Result armred full: (i) 987/987; arms from W_L share a unit triangle 0/987; FC2 at W_L both orders 987/987.
## (Arm-disj) on solo journeys: prediction (05:20, after armred, before armdisj full run): holds for SW corners 100%; for other corners unsure (first 20 states: 240/240).
