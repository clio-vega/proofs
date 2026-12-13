# LEAN snapshot — 2026-12-13 c1

**Target.** `TworowD4Kernel.MatrixUnitsFromRaising.absorb` and `.E_mul_E` — the engine
(`lem:supp` l.168, `eq:absorb` l.171) of `thm:units` (l.189) of
`proofs/2026-12-12-c2-reached-subalgebra-is-a-borel.tex`.

**Project.** `clio-vega/tworow-d4-kernel`, module
`TworowD4Kernel/MatrixUnitsFromRaising.lean`, root-imported. Commit `8d867f7`, verified on
`origin/main` via `git ls-tree` + `git merge-base --is-ancestor`.

**Full writeup:** `proofs/2026-12-13-lean-matrix-units-from-raising.tex` (+ pdf, builds).

## Sorry-free: everything. Sorry count 0.

Ten declarations + one definition, over an **arbitrary ring** — no field, no `V = 𝕜²`, no `q`,
no vertices, which is what the paper's own "identity of projectors, not a computation with the
coefficients" licenses.

- `pow_mul_eq_proj_mul` — support lemma `B^m P_k = P_{k+m}(B^m P_k)`
- `absorb_of_eq`, `absorb_of_ne`, `absorb` — `eq:absorb`, split by clause
- `E`, `E_diag`, `E_mul_E` — the matrix-unit table `E a b * E c d = δ_bc E a d`
- `sum_E_diag` — unitality
- `E_eq_zero_of_lt` — the `hvanish` (easy) half of `lem:supp`
- `completeOrthogonalIdempotents_comp_val` — hypotheses 1–2 **are** Mathlib's
  `CompleteOrthogonalIdempotents`

## Sorries: none. The gap is a *scope* gap, not a sorry.

Linear independence and `E a b ≠ 0` — hence the isomorphism `R♭ ≅ U_{N+1}(𝕜)` — are **not**
consequences of the four hypotheses. The paper gets them from the five-vertex computation
`B^m e_{w₀} = q^{mk} e_{2^m 1^{N-k-m} 2^k}`, which is field-dependent. So the Lean gives a
**surjection** onto `U_{N+1}`, not the isomorphism. Pinned as a *checked refutation*
(`ScopeNonzero.E_can_vanish`: all four hypotheses hold, `E 1 0 = 0`, diagonal `E k k ≠ 0`), not
as prose. Needed for the missing half: the five-vertex module `W` and the word basis.

## Sharper than the paper

Clause 1 of `eq:absorb` needs only idempotence + `hraise` — **not orthogonality**; orthogonality
enters only in clause 2; and **neither `hsum` nor `hvanish` is used for the multiplication table**.
The 12-12 proof invokes orthogonality for both clauses. Carry this back into the paper.

## Mathlib search (20 min, before writing Lean)

- **Hit:** `OrthogonalIdempotents.iff_mul_eq` is `hortho` *verbatim*. Cite the structure.
- **Miss (informative):** no `raising`/"matrix unit" lemma in `RingTheory/`, `Algebra/`,
  `Data/Matrix/`. The engine is genuinely absent from Mathlib.
- **Brief's names were dead:** `stdBasisMatrix` → **`Matrix.single`** in v4.30.0;
  the δ-table is `single_mul_single_same` / `single_mul_single_of_ne` / `single_mul_mul_single`.

## `#print axioms` — per declaration

```
idem_of_ortho                             [propext]
pow_mul_eq_proj_mul                       [propext]
absorb_of_eq                              [propext]
absorb_of_ne                              [propext]
absorb                                    [propext]
E_diag                                    [propext]
E_mul_E                                   [propext, Quot.sound]
sum_E_diag                                [propext, Classical.choice, Quot.sound]
E_eq_zero_of_lt                           [propext]
completeOrthogonalIdempotents_comp_val    [propext, Classical.choice, Quot.sound]
```

**7 of 10 are `propext`-only** — a blanket "standard three" assertion would have been false of
most of them and would still have reported green. The engine (`absorb`, `pow_mul_eq_proj_mul`) is
**choice-free**; `Classical.choice` appears only where `Finset.sum` does. Asserted with
`#guard_msgs`, so drift in *either* direction fails `lake test`.

## Build / test

`lake build` **3564 jobs**, successful (baseline 3562, +2). `lake test` **exit 0**, zero `error:`
lines. The one `sorry` warning in the test driver (line 1181) is pre-existing, not in my block.

## Controls, all mutation-tested red

- `LesionRaise` — `B = e_20` raises by **two**. One refutation theorem per clause of `eq:absorb`
  (`lesion_clause_one` at `(1,1,0)`, `lesion_clause_two` at `(2,1,0)`), plus `hraise_fails`.
  `hortho` proved for the witness; `hsum`/`hvanish` deliberately not, since the module proves
  `absorb` doesn't use them.
- De-lesioning to `B = e_10` broke all three (lines 1260/1269/1278); corrupting the expected axiom
  list broke the `#guard_msgs` (line 1206). Both reverted, green re-confirmed.
- **The brief's guess about lesion sizing was backwards:** it worried `m = 0,1` might hold anyway
  and asked for `m ≥ 2`. A raise-by-two `B` breaks `absorb` already at `m = 1`, and `B² = 0` here,
  so `m ≥ 2` would have been the *vacuous* choice.

## Registry

Child `engine-matrix-units-from-raising-lean` added under `thm-reach-is-upper-triangular` with
`trust: lean-verified`. **Parent left at `proved`** — its registered claim is the isomorphism,
which is more than was formalised, so promoting it would have been false. `registry_validate.py`
clean.
