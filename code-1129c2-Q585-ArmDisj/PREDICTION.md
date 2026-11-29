# PREDICTION — PROVE 2026-11-29 c2 (Arm-disj), written before any run

Setting: M = midpoint of X_f, D=(0,1), u1=(1,-1), u2=(1,0), N=M+u1, V=N+u2 (common end of K[f+1] and H[f+1]).
Known (c1): B-arm vertices satisfy k_B >= k_B(M)+1 (a+b >= a_M+b_M+1); C-arm vertices satisfy k_C >= k_C(M)+1 (b <= b_M-1).
So any shared triangle lies in the 60-degree wedge W at V between directions u1 and u2.

P1 (wedge occupancy). I expect BOTH arms to enter W at a positive fraction of corners (otherwise the c1 tex would
have found a plane separator); guess: C-arm enters W often (it moves by u1,u2), B-arm less often.
P2 (lift LP). I expect NO single lift height (lambda0, lambda1) on Z^4 = Lambda0 x Lambda1 separates the arms'
hexagon vertices. Reason: the plane null came from both arms drifting to B∩C; the lift only adds the difference
P0-P1 direction, and I do not see why that would split the arms. Confidence ~60%.
P3 (label path). Unknown; ~35% that each arm's regions carry one label family.

## Results so far (appended after wedge.py, full size-5, 4871 corners)
- B-arm vertices k_B >= k_B(V) 4871/4871; C-arm vertices b <= b_V 4871/4871 (c1 bounds, re-measured at V).
- Wedge W occupancy: neither 3450, only B 819, only C 590, BOTH 12. P1 partly right: both enter, but jointly only 12 times.
- liftsep.py (full size 5, 3173 corners with both arms non-empty): integer lam in [-2,2]^4 strictly separating tau-tile
  centroids (B-arm > C-arm): exactly 8 survive, the positive span of s0=(1,1,0,0) [a+b on Lambda0] and s1=(0,0,0,1)
  [b on Lambda1]. Plane control (l0==l1): 0 survivors. **P2 was WRONG** (I predicted no lift separator).

## Prediction before liftmono.py (written before the run)
Criterion: lam monotone along a step iff lam >= 0 on the lifted forward generators. For s0+s1:
B needs: u1-forward lifts never into Lambda1 (else -1).  C (upper bound) needs: u2-forward never into Lambda0.
I predict: s0 lower-monotone on all B-journeys and s1 lower-monotone on B; s0, s1 upper-monotone on C. ~50%.

## Prediction before verify.py (written before the run; proof drafted at this point)
Proof: s0 lower-mono on B, upper-mono on C (and s1 likewise) per step [liftlocal 12/12+12/12]; at the branch both new
rhombi contain the lift V~ of the apex V, so min_{R^B} s = s(V~) = max_{R^C} s for s0 and s1; no tile is constant in both.
Hence the STRONG form: B-steps >= f+1 and C-steps >= f+1 share no unit triangle.  Predictions for verify.py:
 V1 lift-mono (both s, every step, every journey of every nest-A corner): 100%.
 V2 B-arm tiles >= s(V~), C tiles (from f+1) <= s(V~): 100%.  V3 strong Arm-disj: 100%.  c1-form: 100%.
 L1 lesion (B-arm of x vs C-journey-from-f'+1 of a DIFFERENT corner x' on the same board): intersections occur
    (guess 5-30% of pairs), and EVERY intersecting pair violates s0 or s1 bound (the bound implies disjointness).

## Results (appended after the runs)
- liftlocal.py: s0, s1: B lower 12/12, C upper 12/12. Lesion heights fail somewhere (P1 B 10/12; P2 C 6/12; P2+P3 C 10/12;
  P0 C 8/12; plane k_B C 10/12; plane b B 10/12).  P-liftlocal prediction (~50%) came out TRUE.
- liftmono.py full size 5 whole journeys: 4871/4871 for s0, s1, s0+s1, both targets.
- verify.py size 5 full (5194 boards, 4871 corners): V1 71014/71014 B steps, 60590/60590 C steps; V2 4871/4871 both;
  V~ corner of R^B and R^C 4871/4871; V3 strong and c1-form 4871/4871.  L1 lesion: 342/1361 cross-corner pairs intersect
  (25%, inside the predicted 5-30%), and 342/342 of them violate the s-bounds (as the proof requires).
