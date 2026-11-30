# LEAN 2026-11-30 c1 — Q585 (Arm-disj): Lemma lift + Lemma const in the kernel

**Target.** `proofs/2026-11-29c2-Q585-ArmDisj.tex`, Lemma `lem:lift` (l.74–124, Table `tab:lift`, 24 rows)
and Lemma `lem:const` (l.157–166). Project `lean/tworow_d4_kernel`, new module
`TworowD4Kernel/Q585ArmDisj.lean` (inside the `["TworowD4Kernel","TworowD4Kernel.+"]` glob; imports only
`TworowD4Kernel.Q597FanStep`). Commit **597c326, local only (PAT dead, not pushed)**. `lake build`: green, 0 warnings in the module.

## What builds, sorry-free (0 sorries in the module)

| declaration | content |
|---|---|
| `lemma_lift` | all 24 good configs (`Q597FanStep.goodList`, generated in Lean from the hand rule; no Python data), `s₀=P₀+P₁`, `s₁=P₃`: (B) `min_{V(S)} s ≥ min_R s`, `min_{R'} s ≥ min_R s`; (C) the max/≤ duals. `decide +kernel`, no `Finset.sort` |
| `lemma_lift_B`, `lemma_lift_C` | the same with the quantifiers unfolded (`∀ P ∈ X, ∃ Q ∈ R, s Q ≤ s P`) |
| `cfg_count`, `R'_integral`, `R'_shape` | 24 configs (12 B), one (S3) rotation each; `R'` = engine's rotation about the corner average (as `migrate.Board.step`'s `rotc`), exact via ×6 scaling, integral, and of shape `{0,(u',0),(u',u'),(0,u')}` with `u' = ±newClass` |
| `table_agrees` | **fidelity only**: 24/24 rows (T, u, corner, word, set of new hexagon vertices) = `liftlocal.out` |
| `lemma_const` | **general form, via the ℤ[√3] normalisation** (not only the 3 fan side-pairs): every unit triangle `{0,c,ρc}`, `c` among the 12 unit vectors of Λ₀∪Λ₁, and every square `{0,(v,0),(v,w),(0,w)}` with `Φ(v,0) ⊥ Φ(0,w)` exactly (`isSquareZ Z1`, = real orthogonality by `isSquareZ_real`) has `s₀` or `s₁` non-constant |
| `squares_count`, `fan_squares_perp` | 12 perpendicular Λ₀×Λ₁ pairs (non-vacuity); every fan square of the 24 configs is one of them |
| stretch: `chain_lower`, `chain_upper` | induction along a journey: `t ≤ s` on `R 0` + per-step (B) inequalities ⇒ `t ≤ s` on every later rhombus and every hexagon vertex (dual for C) |
| stretch: `step_of_translate_B/C`, `squeeze` | a `b`-translate of a table config satisfies the per-step hypotheses; both-sided bounds in `s₀,s₁` force both constant (Step 3's contradiction feeds `lemma_const`) |

## Lesions (pre-registered in the module docstring before the first build; all as predicted)
- L1 `lesion_planeKB`: plane `k_B` for `s₀` — (B) 12/12, (C) fails on exactly 2 rows (liftlocal: 10/12). The c1 plane null.
- control `control_planeB`: plane `b` fails exactly 2 B-rows.
- L2 `lesion_swap`: senses swapped — fails on some B-row and some C-row for both `s₀` and `s₁`.
- L3 `lesion_const90`: Λ₁ embedding turned +60° puts `(1,-1,0,0)`, `(0,0,1,0)` at 90°; that square is doubly constant (square half fails; triangle half does not use Φ). With the true embedding the pair is not a square.

## `#print axioms`
```
lemma_lift            [propext]
lemma_lift_B / _C     [propext, Quot.sound]
lemma_const           [propext]
table_agrees          [propext, Classical.choice, Quot.sound]
chain_lower / _upper  [propext, Classical.choice, Quot.sound]
step_of_translate_B/C [propext, Quot.sound]
```
All within the standard three; no `sorryAx`, no `native_decide`.

## Not covered (by hand, deliberately not formalised)
- Lemma reg: every step of a journey is a `b`-translate of one of the 24 (`step_of_translate_*` takes it as hypothesis).
- Lemma apex, Steps 1–3 of the main proof (REVIEW cold-reads them).
- "Every board triangle/square tile has these shapes" is the tile definition of the setting, not proved here.

## Registry
`q585-ybe-train-vs-commutor.json`: new child `Q585-SW-Arm-disj-lift-kernel` (lean-verified,
`lean: Q585ArmDisj.lemma_lift`) under `Q585-SW-Arm-disj` (kept **proved**). Siblings `Q585-ArmDisj-lift-mono` /
`-noconst` keep `proved`, and their verification fields now point to the kernel node. Validator: OK. Backup `.bak-1130-lean`.
