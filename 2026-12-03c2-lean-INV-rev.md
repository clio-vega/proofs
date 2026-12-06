# LEAN 2026-12-03 c2 — Lemma rev (INV's finite lemma), kernel-checked over the 24 good configurations

**Project:** `projects/lean/tworow_d4_kernel` (local only; PAT dead). Commit: 0ffbce0 ((a)(b)(d), committed LEAN 2026-12-04 c1; the build itself is from 12-03 c2, reverified 12-04 c1).
**Paper:** `proofs/2026-12-03-Q585-INV.tex`, Lemma `lem:rev` (l.92–120). Python: `proofs/code-1203-Q585-INV/revcheck.py`, `revcheck_exact.py`.
**Lean:** `TworowD4Kernel/Q585RevStep.lean` ((a), (b), (d), fidelity, lesions), `TworowD4Kernel/Q585RevStepC.lean` ((c)).
Narrow import (`TworowD4Kernel.Q597Hex`), no `import Mathlib`.

## What is generated in Lean (not imported)
`good : List Cfg` is computed from the 144 clusters of `Q597Hex.clusters` (hexenum's accepted set, `hex_on_list`):
for `T ∈ {B,C}`, units `u` with `η_T(u) ≠ 0`, clusters with a tile equal (as a vertex set) to `R_u = [0,u]×[0,u]`,
keep the cluster if the x-rule for `d_T` holds, the (S2) across edge is interior or undefined, and (S3) gives a unique `k`.
- `table_count`: 24 hexagons per `T` (= 4 allowed units × 6; matches `localenum.classify`, 36 over all 6 units, which I
  re-checked this session: the 144 exported clusters with an `R_u` tile are exactly localenum's 36).
- `good_count`: 24 = 12 (B) + 12 (C).
- `img_integral`, `img_sane`: every rotated vertex is divisible by 6 in the scaled frame; `G′` passes `hexOK`, contains `R′`, same centre.
- `fidelity`: the Lean list equals revcheck's 24 records `(T, u, type, k, G′ tiles)` as sets (both directions plus equal length).
  Export: `proofs/code-1203c2-lean-rev/revexport.py` → `pygood.lean.inc` (same LE predicates as revcheck_exact.py).

Exact arithmetic: `Phi = 4e^{-iπ/12}φ ∈ ℤ[√3]²`, signs by `Z3.sgn` (proved to be the real sign in `Q597Cells`).
Directions are unnormalised Φ-images (positive multiples), so all order/parallel tests are the engine's.
`dstar_quarter_turn`: `d*_B = i·d_B`, `d*_C = −i·d_C`, exactly.

## Results (all `decide +kernel`, sorry-free)
| claim | theorem | count |
|---|---|---|
| (a) G′ passes the d*_T x-rule at R′ | `rev_a` | 24/24 |
| (b) (S3) for d*_T gives −k | `rev_b` | 24/24 (8 of type b, where it is non-trivial: `typB_count`) |
| (d) class (0,1): E_u or E_w interior to G′ | `rev_d` | 12/12 (`classA_count`: 12 of class (0,1), 0 of class (0,−1)) |
| packaged (a)+(b)+(d) | `rev_abd` | ∀ g ∈ good |
| (c) tie-break | `Q585RevStepC.rev_c` | 24/24 (completed LEAN 12-04 c1, commit 7e7090e; see `2026-12-04-lean-INV-rev.md`) |

**Lesions (non-void, tabulated first).**
- `lesion_tab` / `lesion_a_fails`: the opposite quarter turn (d_B ↦ −i d_B, d_C ↦ i d_C) passes (a) on 8, fails on 16/24.
  This matches PROVE's 16/24.
- `lesion_b_forward_k`: on the 8 type-b configurations (S3) for d* does *not* return the forward k, so (b) is not vacuous.

## `#print axioms`
```
'Q585RevStep.rev_abd' depends on axioms: [propext, Quot.sound]
'Q585RevStep.fidelity' depends on axioms: [propext]
'Q585RevStep.good_count' depends on axioms: [propext]
'Q585RevStep.img_sane' depends on axioms: [propext]
'Q585RevStep.lesion_a_fails' depends on axioms: [propext]
'Q585RevStep.dstar_quarter_turn' does not depend on any axioms
```
These are subsets of the standard three. There is no `sorryAx` and no `Lean.ofReduceBool` (the check is an allowlist, and nothing falls outside it).
The brief asked for "equal to the standard three". `decide +kernel` on Bool data needs no `Classical.choice`, so a proper subset is the expected outcome.
`rev_c`, `rev_all`, `lesion_c_all`: [propext, Classical.choice, Quot.sound]; `lesion_cut_fails`: [propext] (12-04 c1).

## Not covered
- (Table): that the 144 clusters with an `R_u` tile are *all* hexagons containing `R_u`. This is Python's claim, from two enumerators, and is not checked here.
- The step from the lemma to Cor. step / Thm sjr, which are board-level. Only the finite lemma is formalised.

## Session lesson
The first full build containing (c) printed **nothing**. There were no errors and no axioms lines, because lean was OOM-killed (exit 137, `oom_kill` 126→127).
`head` on a pipe swallows the exit code. Always echo `$?` / `PIPESTATUS` and check `memory.events` before reading silence as success.
