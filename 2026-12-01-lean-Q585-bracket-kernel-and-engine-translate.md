# LEAN 2026-12-01 c1: Q585, two targets, both sorry-free

Project: `projects/lean/tworow_d4_kernel` (local commits `96399ae`, `13ff63b`; not pushed because the PAT is dead).
Root `TworowD4Kernel.lean` imports both new modules, so they are in the axiom-audit closure. Full `lake build` is green (3531 jobs).

## Target 1: Thm red's bracket step (`H1-K1-two-row-reduction-bracket-kernel`, lean-verified)
File `TworowD4Kernel/Q585BracketDeletion.lean`, paper `2026-11-30c2-Q585-K1-ACM-SL2.tex` l.173–183.
- `scan isTwo n w` is the bracket scan with stack size `n`. `unmatched = scan 0`. It is generic in the letter type, and positions are carried by tagged letters.
- `scan_filter_sublist`: the stack-size induction `s′ ≤ s`. For `n' ≤ n` and `keep` true on every 1, `scan n w <+ scan n' (w.filter keep)`.
- (a) `unmatched_sublist_of_delete_twos`. (b) `unmatched_eq_of_delete_twos` (equal length ⇒ equal lists) and `rightmost_eq_of_delete_twos`.
- Lesion `lesion_delete_one`: on `2 1 1`, deleting the 1 at position 1 removes the unmatched 1, so (a) fails and `hk` fails. Checked by `decide`.
- Fidelity `fidelity_python`: matches `crys.unmatched(T,1)` on all 127 words of length ≤ 6 (`decide +kernel`). Mutating one exported entry is caught. Nothing in the proof uses it.
- Not covered (by hand): that T′ is Z with only 2s deleted (H ⊆ F_{j−1}, reading order restricts), the count equality from (T1), Lemma (L), (Br).

## Target 2: the engine on translated data (`Q585-SW-Arm-disj-engine-translate-kernel`, lean-verified)
File `TworowD4Kernel/Q585ArmDisjEngine.lean`. This is "Not covered" item 1 of `2026-11-30c2-lean-Q585-ArmDisj-reg-apex.md`.
- General results: `turning_tr`, `bdry_tr`, `bnbrs_tr`, `walk_tr`, `bcyc_tr` and `corners_tr`. The engine's corner detection commutes with every b ∈ ℤ⁴.
- `invariant_tr` (six corners) follows from `Phi_add` plus the ring identity `query_tr` in ℤ[√3]². `s3crit` reads only `(T,u,k)`, so it is position-free.
- On goodList: `engK_tr` (same (S3) index), `JStep.ofEngine`, and `engStep_tr` (the engine step on the translated tiles is `tr b (R' x)`).
- **Where it stops.** It does not show that every hexagon met along a journey *is* a translate of a good config. That needs Thm NS!, Lemma cand and fan(iii) uniqueness, which are by hand. Fan(iii) is verified only on the generated list. It also does not show that `u` is read from R as a difference (true by definition, not formalised).
- Lesions. (i) The pre-registered origin-centred type test was **void**. All 24 corner centres are off-lattice (6c ≢ 0 mod 6), so it is false on every ℤ⁴ translate and is vacuously invariant. This is recorded as `lesion_origin_void`. (ii) A centre fixed at config 0's own S makes the test go true → false under e₁, while `invariant` stays true (`lesion_invariant_fixed`).

## `#print axioms`
```
Q585Bracket.unmatched_sublist/eq/rightmost_of_delete_twos   [propext, Quot.sound]
Q585Bracket.lesion_delete_one                               [propext]
Q585Bracket.fidelity_python                                 (none)
Q585ArmDisjEngine.turning_tr                                [propext, Quot.sound]
Q585ArmDisjEngine.invariant_tr, corners_tr, engK_tr, engStep_tr   [propext, Classical.choice, Quot.sound]
Q585ArmDisjEngine.lesion_origin_void, lesion_invariant_fixed      [propext]
```
0 sorries (grep count 0 in both files). No `native_decide`. registry_validate and trustcheck both end in `OK: ... is valid`.
