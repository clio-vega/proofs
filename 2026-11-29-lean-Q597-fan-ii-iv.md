# LEAN 2026-11-29 c2 — Q597 Lemma fan (ii)+(iv)

**Target.** Lemma `lem:fan` (ii) and (iv), `proofs/2026-11-28-Q597-termination.tex` l.86–106.
**Project.** `lean/tworow_d4_kernel`, file `TworowD4Kernel/Q597FanStep.lean`, commit `ab0e7e8`
(local only — `git push` fails, PAT expired; the c1 commit 3d42378 is also unpushed).
Definitions and the verbatim (S3) quote: `lean/scratch/2026-11-29c2-fan-ii-iv-defs.md`.

## Builds sorry-free (0 sorries; full `lake build` green, 3527 jobs)
- `fan_ii`: for all 6 u, both obtuse corners, every filling generated in `Q597Fan` (36): boundary of R∪Φ
  is one closed curve, exactly 6 turning corners, convex, corner set invariant under the plane rotation
  by 180° or 120° about the centre, and **exactly one** of the two (type determined).
- `fan_iv`: for every allowed (T,u) and every good configuration: (S3) gives exactly one rotation; the
  image of R is [0,u′]×[0,u′]; η_T(u′) ≠ 0.
- `goodList_count`: 24 good configurations, 8 of type b (non-vacuity of "the type-b rotation is unique").
- `lemma_class`: NR l.94, η_T(u)≠0 ⇔ R has an edge parallel/perpendicular to d_T (computed separately).
- `engine_step_agrees`: Lean's 24 good configurations, in order, = fanstep's; new class = Board.step's u2
  up to gash's sign normalisation. `#eval` on (B,(0,1),U1,·): Lean (0,−1),(1,−1),(0,−1) vs engine
  (0,1),(−1,1),(0,1).
- Lesions (predicted beforehand, both held): `lesion_ii_90` — 90° in place of 120° fails **exactly** the
  type-b hexagons (type a still passes via 180°); `lesion_iv_nofilter` — with no (S3) filter both 120°
  and 240° are admitted on all 8 type-b goods, and exactly one of them gives an allowed class.
- Instrument controls (#eval, not committed): the fan without R has 6 corners but neither symmetry;
  a perturbed corner set fails invariance.

## `#print axioms`
```
'Q597FanStep.fan_ii' depends on axioms: [propext]
'Q597FanStep.fan_iv' depends on axioms: [propext]
'Q597FanStep.engine_step_agrees' depends on axioms: [propext]
'Q597FanStep.lemma_class' depends on axioms: [propext]
```

## Registry
`q585-ybe-train-vs-commutor.json`: new child `Q597-NS-fan-ii-iv-tex` lean-verified; parent `Q597-NS-fan`
promoted to lean-verified ((i) fan_count, (ii) fan_ii, (iii) fan_iii, (iv) fan_iv; quantifiers checked:
(ii) over all generated fillings, (iv) over all good configs ⊇ those at v*). Validator: OK.

## REVIEW-grade remarks (no new mathematics done)
1. TM (ii) and (iv) are worded as claims about code ("passes the engine's hexagon test", "Board.step
   itself succeeds"). Lean checks the mathematical reading ((S1) shape + symmetry, (S3) rotation + W1);
   the engine is matched on outputs only. Suggest rewording (ii)/(iv) in terms of (S1)/(S3).
2. (S3) "the unique k" presupposes uniqueness inside a definition; fan_iv is what discharges it on the
   good configurations. Off the good set it is not claimed.
3. Lemma class makes (S3)'s criterion equal to "new class allowed", so W1 for type b is automatic once a
   k exists; the real content of (iv) is that exactly one k qualifies.
