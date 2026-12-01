# LEAN 2026-11-30 c2: Q585 (Arm-disj). Lemma reg equivariance, Lemma apex Values, and Step 3 in the kernel

**Target.** `proofs/2026-11-29c2-Q585-ArmDisj.tex`: Lemma reg as used in the proof of Lemma lift (l.84–88), Lemma apex *Values* (l.144–155), and §sec:proof Step 3.
Project `lean/tworow_d4_kernel`, new module `TworowD4Kernel/Q585ArmDisjReg.lean` (imports `Q585ArmDisj`). The root `TworowD4Kernel.lean` now imports both
`Q585ArmDisj` and `Q585ArmDisjReg`. Before this, c1's module was outside the axiom-audit import closure. Commit **5c92cf7, local only (PAT dead)**.
`lake build TworowD4Kernel`: green, no warnings in the module. **0 sorries.**

## What builds, sorry-free
| declaration | content |
|---|---|
| `protk_add`, `rotS_translate`, `div6_translate`, `sum_tr` | `ρ^k` is additive. So the ×6-scaled rotation about a centre commutes with translation, and the corner sum of a translated list is `|cs|·b + Σ` |
| `stepR`, `stepR_cfg` | the engine step: rotate `R` by `60k°` about the average of the corners. For a good configuration this is c1's `R'` (definitional, after `generalize`) |
| **`stepR_translate`** | **Lemma reg's equivariance, in general**: for every `b ∈ ℤ⁴`, every 6-corner list, every `R` and every `k`, `stepR (b+cs) k (b+R) = b + stepR cs k R`. No enumeration |
| `JStep`, `JStep.ofCfg`, `JStep.next_eq`, **`JStep.lift_B/C`** | a step given as the `b`-translate of a `goodList` config, with next rhombus = the engine step on the translated data. Its next rhombus is `b + R' x`, and it satisfies Lemma lift's (B)/(C) inequalities. The hypothesis of `step_of_translate_B/C` is discharged. `ofCfg` gives non-vacuity |
| **`apex_values`** | for every `Ṽ`: `Ṽ ∈ R^B ∩ R^C`, `s Ṽ ≤ s` on `R^B = Ṽ+{0,(w,0),(0,w),(w,w)}`, and `s ≤ s Ṽ` on `R^C` (with `w'`), for `s₀, s₁`. So `min_{R^B} s = s Ṽ = max_{R^C} s` |
| `const_tr` | Lemma const, translated: no `b + tri c` and no perpendicular `b + sq v w` has `s₀` and `s₁` both constant |
| **`step3`** | Step 3 as one theorem. The inputs are: journeys starting at `Ṽ + rh w` and `Ṽ + rh w'`; per-step lift inequalities; and a tile `σ` whose vertices lie in B-hexagon `j < n_B` and C-hexagon `k < n_C`. Conclusion: `False` |

## Lesions (pre-registered in the module docstring before the first build)
- reg-L1 `lesion_fixed_centre`: rotating about the *untranslated* centre breaks equivariance on **24/24** configs at `b=((1,0),(0,0))`. As predicted.
- reg-L2 `lesion_corner_centre`: rotating about the first turning corner. LEAN.md predicted that this breaks equivariance or integrality. I predicted, in writing, that it breaks **neither**, because the centre still moves with the config and is integral. The kernel agrees with my prediction. `lesion_corner_equivariant` proves equivariance in general, and `lesion_corner_not_engine` shows the image differs from the engine's `R'` on some config. **So equivariance is a property of every centre that moves with the configuration. What singles out the corner average is fidelity to the engine (`stepR_cfg`), not the reg argument.**
- apex-L `lesion_apex_swap`: with `w` and `w′` swapped, the Values inequalities fail for some `s ∈ {s₀,s₁}`. As predicted.

## Not covered (by hand; these are hypotheses or definitions in Lean)
1. **That every journey step is a `JStep`.** This is c1 Lemma reg via Thm NS!, Lemma cand and Lemma fan(iii). It also needs the engine's turning-corner detection and (S3) index `k` to be computed identically from translated data. That needs `Phi` linearity pushed through `turning`/`invariant`/`s3crit`. `Phi_add` exists, so this is the natural next Lean target. It was not attempted.
2. The apex **common-corner** part ((Hex) + Euler). It enters `step3` as the shared `Ṽ` in `hRB0`/`hRC0`.
3. Steps 1–2 (σ lies in a hexagon of each journey). These are the hypotheses `hσB`, `hσC`.

## `#print axioms`
```
stepR_translate, JStep.lift_B/C, JStep.next_eq, apex_values, const_tr, lesion_corner_equivariant  [propext, Quot.sound]
step3                                                                                              [propext, Classical.choice, Quot.sound]
stepR_cfg, lesion_fixed_centre, lesion_corner_not_engine, lesion_apex_swap                         [propext]
```
All of these are within the standard three. There is no `sorryAx` and no `native_decide`.

## Registry
`q585-ybe-train-vs-commutor.json`: there is a new child `Q585-SW-Arm-disj-reg-apex-kernel` (lean-verified, `lean: Q585ArmDisjReg.step3`) under `Q585-SW-Arm-disj`, which stays **proved**.
Backup `.bak-1130c2-lean`. The diff is 13 lines. Results: `registry_validate.py` OK. trustcheck (run from `memory/` with `--sources reading/sources.json --files-dir ..`) gives `OK: … is valid`.
Note: from `projects/` without `--sources`, trustcheck prints 2971 sources problems, which are the known false misses.
