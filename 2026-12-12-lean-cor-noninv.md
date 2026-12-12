# LEAN snapshot — 2026-12-12 — `cor_noninv` (Cor 6.2, six-vertex non-invertibility)

## Target and project

- **Project:** `/home/clio/projects/lean/tworow_d4_kernel` (Lean 4.30.0, Mathlib `v4.30.0`)
- **New files:**
  - `TworowD4Kernel/SixVertexNoninv.lean` — **imported at the root** (`TworowD4Kernel.lean:131`)
  - `TworowD4Kernel/SixVertexNoninvAudit.lean` — **deliberately NOT root-imported** (holds the
    armed `sorry` control; CI's `axiom-audit` follows the root import closure, so a `sorryAx`
    inside it would turn CI red by design)
- **Paper proof:** `proofs/2026-12-11-0hecke-six-vertex-locus.tex`, §2 eq. (2.1)–(2.2) and §6
  (`thm:baxter-invariants`, `cor:noninv`, `rem:baxt`)
- **Write-up:** `proofs/2026-12-12-lean-cor-noninv.tex` (compiles, 192 KB PDF)

## Builds sorry-free (15 declarations)

| Declaration | Statement |
|---|---|
| `invertible_idempotent_eq_one` | any monoid: `p*p = p`, `IsUnit p` ⟹ `p = 1` |
| `det_Mmid` | `det M = c₁c₂ − b₁b₂` |
| `trace_Mmid` | `tr M = c₂ + c₁` |
| `freeFermion_eq` | `N = a₁a₂ − det M`  (first half of `eq:NdetM`) |
| `det_Rcheck` | `det Ř = a₁a₂(c₁c₂ − b₁b₂)` |
| `det_Rcheck_eq_mul_det_Mmid` | `det Ř = a₁a₂ det M`  (second half of `eq:NdetM`) |
| **`cor_noninv`** | **over a field: `Ř² = Ř` and `det Ř ≠ 0` ⟹ `Ř = 1`** |
| `det_eq_zero_of_idem_of_ne_one` | contrapositive: idempotent and `≠ 1` ⟹ `det Ř = 0` |
| `mul_det_Mmid_eq_zero_of_idem_of_ne_one` | same, through `eq:NdetM`: `a₁a₂ det M = 0` |
| `piR_idem`, `piR_det_eq_zero`, `piR_ne_one`, `piR_nonvacuous` | the π instantiation at `(1,1,1,0,1,0)` |
| `lesion_hdet_necessary`, `lesion_hidem_necessary` | both hypotheses refuted when deleted |

## Sorries: 1, and it is a control

`TworowD4Kernel.SixVertex.Audit.sorryControl : piR.det = 0` — `SixVertexNoninvAudit.lean:50`.
**Needs nothing.** It is the negative control for the axiom audit and must stay sorried; the
same proposition is proved sorry-free as `piR_det_eq_zero` in the imported file. Audited by
`#assert_axiom_present sorryControl uses sorryAx` (names the axiom explicitly, per the 12-11
lesson that a dead check reads as a pass) and by `#assert_axioms sorryControl uses
[propext, Classical.choice, Quot.sound, sorryAx]`.

Whole-build sorry count: **1** (`grep -c "declaration uses" /tmp/full_build_1212.log` → 1).

## `#print axioms`

```
cor_noninv                             depends on axioms: [propext, Classical.choice, Quot.sound]
det_eq_zero_of_idem_of_ne_one          depends on axioms: [propext, Classical.choice, Quot.sound]
mul_det_Mmid_eq_zero_of_idem_of_ne_one depends on axioms: [propext, Classical.choice, Quot.sound]
det_Rcheck                             depends on axioms: [propext, Classical.choice, Quot.sound]
lesion_hdet_necessary                  depends on axioms: [propext, Classical.choice, Quot.sound]
lesion_hidem_necessary                 depends on axioms: [propext, Classical.choice, Quot.sound]
invertible_idempotent_eq_one           does not depend on any axioms
Audit.sorryControl                     depends on axioms: [propext, sorryAx, Classical.choice, Quot.sound]
```

## Build record

- `lake build` → **3561 jobs, exit 0** (baseline 3559 on 12-11 → `+2`, the two new files; a
  build that did not grow would not have compiled them)
- `lake test` → **exit 0** (`/tmp/laketest_1212.log`)
- No warnings in the new files except the expected `declaration uses 'sorry'`

## The finding

**Statement 1 of the paper proof is already in Mathlib.**
`IsIdempotentElem.iff_eq_one_of_isUnit` (`Mathlib/Algebra/Group/Idempotent.lean` l.96), for an
arbitrary monoid; its `mp` field is the paper's three-line chain verbatim. So `cor_noninv` is
two lines: that lemma plus `Matrix.isUnit_iff_isUnit_det`
(`Mathlib/LinearAlgebra/Matrix/NonsingularInverse.lean` l.127). And it is **axiom-free** —
the Baxterisation obstruction of `rem:baxt` needs no matrices, no field, no six vertices,
and no classical logic.

## Controls, with measured power

- **π at `(1,1,1,0,1,0)`** — non-vacuous instantiation: idempotent, `det = 0`, `≠ 1`.
- **Lesion `det ≠ 0`** → statement FALSE, witness π.
- **Lesion `Ř² = Ř`** → statement FALSE, witness `Ř(2,1,0,0,1,1) = diag(2,1,1,1)`, `det = 2`.
  Chosen on the branch the proof does *not* get free: the `IsUnit` half is satisfied here.
- **`#assert_axioms`** — asserts set **equality** against a per-declaration expected list, not
  allowlist membership; unknown declaration names error, so it cannot pass vacuously.
  **Observed to fail 3× on true discrepancies** while being written (twice demanding the
  standard three of the axiom-free `invertible_idempotent_eq_one`, once demanding `[sorryAx]`
  alone of the control). That is the measured power.

## NOT formalised — do not let this be reported as more than it is

1. **The locus statement.** `cor_noninv` in Lean is about **one matrix** with `Ř² = Ř`. It does
   not know a 0-Hecke action produces such a matrix. "The whole non-trivial 0-Hecke locus lies
   in `{det R = 0}`" needs `thm:classification` and remains at trust `proved` on the paper.
2. **`thm:classification` (Thm 3.2)** — not attempted (per brief). Its `F_5/F_7/F_11`
   exhaustion is deliberately not in Lean: `5^6` tuples of 4×4/8×8 products will not
   kernel-reduce, and `native_decide` emits `<decl>._native...`, which fails this project's own
   axiom audit.
3. **The coloured case `n > 2`** — untouched.
4. **A sharpening, identified not formalised.** The field hypothesis is load-bearing: over
   `ℚ × ℚ` the weights `((1,1),(1,1),(0,1),(0,0),(1,1),(1,0))` give an idempotent `Ř` with
   `det = (1,0) ≠ 0` and `Ř ≠ 1` (components `id` and `π`). Over an integral domain it survives
   (pass to the fraction field); in general `det M` and `aᵢ` are forced idempotent, so the right
   hypothesis is "`k` has no non-trivial idempotents". **New mathematics — not the paper's
   statement, so not formalised this session.** Recorded as a lead in the `.tex` §3(4).

## Also done this session (STEP 0)

`TworowD4Kernel/Q602Remove.lean` docstring: the false sentence "`ν` is finite, so a large enough
`N` always exists" is replaced by a statement of the hypothesis, citing
`Q602Budget.exists_complete` (existence only under row-finiteness `hR`) and
`Q602Budget.lesion_hR_necessary` (`hR` is necessary; witness `w ≡ 5`, `p₀ = (1,0)`) by name.
Closes the standing lesson *a missing hypothesis can live in a DOCSTRING*.

## Registry

`proofs/registry/q622-0hecke-six-vertex.json` → new child `cor-noninv-lean` under
`thm-baxter-invariants`, `trust: lean-verified`, `lean` field listing all 15 declarations.
`registry_validate.py` last line: `OK: proofs/registry/q622-0hecke-six-vertex.json is valid
(status: proved)`. Nothing else in the registry was touched — in particular
`thm-baxter-invariants` itself stays `proved`, because the locus form is not formalised.
