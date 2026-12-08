# LEAN snapshot — 2026-12-07 c2 — `lem:prefix`

## Target

Discharge `hr` (`r_j ≥ 1`) and `hmono` (`r_j ≤ r_{j+1}`) from
`TworowD4Kernel.UdKP.udkp_iff_rec` by proving Lemma `lem:prefix` of
`proofs/2026-12-06c2-Q602-tropical-KP-vs-migration.tex`.

- **Project:** `lean/tworow_d4_kernel`
- **New module:** `TworowD4Kernel/Q602PrefixLemma.lean` (added to the root
  `TworowD4Kernel.lean`, so CI `axiom-audit` follows it)
- **Headline declaration:** `TworowD4Kernel.PrefixLemma.udkp_iff_rec_of_slide`
- **Registry:** new node `Q602-udkp-prefix-lemma` (`lean-verified`), sibling of
  `Q602-udkp-arithmetic-core` under `Q602-udkp-jdt-slide`; the latter's
  `approach` amended to record that two of its five hypotheses are gone.

## Builds sorry-free (everything; there are no sorries in this module)

`grep -nE "sorry|admit|native_decide|axiom "` → no hits. Full `lake build`
green, 3551 jobs.

| declaration | content |
|---|---|
| `IsPath`, `IsPath.row_le_succ/row_succ_le/row_mono`, `row_const_of_right` | down-or-right paths have weakly increasing row index, increment ≤ 1 |
| `lastTrue`, `lastTrue_le`, `lastTrue_mem`, `le_lastTrue`, `not_of_lastTrue_lt`, `lastTrue_mono` | `s(j) = max {s : p_s ∈ λ^{(j)}}` as a kernel-reducible downward scan |
| `SlideData` | the slide, 3 hypothesis fields: `path`, `entry_zero`, `one_le_row_zero` |
| `SlideData.mem_zero`, `mem_nest` | `p_0 ∈ λ^{(j)}`; `λ^{(j)} ⊆ λ^{(j+1)}` — **theorems**, not hypotheses |
| `SlideData.sIdx_mono` | `lem:prefix`: `s(j)` weakly increasing |
| **`SlideData.rowIdx_mono`** | **= `hmono`** |
| **`SlideData.one_le_rowIdx`** | **= `hr`** |
| `SlideData.mem_iff_le_sIdx` | `lem:prefix`, first claim (the prefix property, feeds `lem:remove`) |
| `SlideData.rowIdx_zero_eq` | `r_0 = k`, *conditional* on `1 ≤ entry 1` (= `lem:leavemu`, supplied) |
| **`SlideData.rowIdx_succ_le`** | **stretch goal: Step 2 of `thm:main`, `r_{j+1} ≤ r_j + 1`** |
| `SlideData.rowIdx_succ_mem` | increment ∈ {0,1}, what `local_iff_rec` consumes |
| `genSlide`, `genSlide_semistandard`, `genSlide_rows`, `genSlide_r_zero_eq` | non-vacuity fixture, `decide`-checked |
| `lesion_col_strict`, `lesion_void_for_prefix` | the lesion and its verdict |
| **`udkp_iff_rec_of_slide`** | `udkp_iff_rec` with `hr` and `hmono` **removed** |

## `#print axioms`

```
'TworowD4Kernel.PrefixLemma.udkp_iff_rec_of_slide'            [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.PrefixLemma.SlideData.rowIdx_mono'            [propext, Quot.sound]
'TworowD4Kernel.PrefixLemma.SlideData.one_le_rowIdx'          [propext, Quot.sound]
'TworowD4Kernel.PrefixLemma.SlideData.rowIdx_succ_le'         [propext, Quot.sound]
'TworowD4Kernel.PrefixLemma.SlideData.mem_iff_le_sIdx'        [propext, Quot.sound]
'TworowD4Kernel.PrefixLemma.SlideData.sIdx_mono'              [propext, Quot.sound]
'TworowD4Kernel.PrefixLemma.SlideData.rowIdx_zero_eq'         [propext, Quot.sound]
'TworowD4Kernel.PrefixLemma.SlideData.rowIdx_succ_mem'        [propext, Quot.sound]
'TworowD4Kernel.PrefixLemma.genSlide_semistandard'            [propext]
'TworowD4Kernel.PrefixLemma.genSlide_rows'                    [propext]
'TworowD4Kernel.PrefixLemma.lesion_col_strict'                [propext]
'TworowD4Kernel.PrefixLemma.lesion_void_for_prefix'           [propext, Quot.sound]
```
Asserted mechanically: all 12 axiom sets ⊆ `{propext, Classical.choice, Quot.sound}`.
Only the composed `udkp_iff_rec_of_slide` needs `Classical.choice`, inherited
from `UdKPKernel`. No `native_decide`.

## Lesion: the pre-registered one is VOID

The brief pre-registered: *"for `hmono`: drop column strictness from
`IsSemistandard` and exhibit an instance where `r_j ≤ r_{j+1}` fails."*

**It cannot fire.** `rowIdx_mono` and `one_le_rowIdx` do not mention
`Semistandard`; their proofs consume only (i) every step of the hole path is
down or right, and (ii) definitional nestedness `λ^{(j)} ⊆ λ^{(j+1)}`. So *no*
column-strictness-violating instance breaks `hmono`. Stated in Lean as
`lesion_void_for_prefix`, not left as prose.

Retargeted onto Step 2 (`rowIdx_succ_le`), which *does* consume column
strictness, it fires. Witness **searched**, not taken first — `slide.py` sweeps
all down/right step sequences of length `L ≤ 4` and all weakly increasing entry
vectors with values `< 3`, maximising `r_{j+1} − r_j` over the non-semistandard
ones:

- maximum divergence **4** against a bound of **1**
- at `p = (1,1)→(2,1)→(3,1)→(4,1)→(5,1)`, `entry = (0,1,1,1,1)`, `r_0 = 1`, `r_1 = 5`
- the witness is a **legal** `SlideData` (all three fields `decide`-check), so
  not structurally vacuous
- and `r_0 ≤ r_1` still holds on it

All four facts in `lesion_col_strict`.

## Non-vacuity and census

`genSlide` is externally computed by
`proofs/code-1207c2-lean-prefix/slide.py` (enumerates the 0-filled semistandard
skew tableaux of shape `(3,3,2)/(2,1)`, runs the slide rule of `§One slide`):
hole path `(1,2)→(2,2)→(3,2)`, entries `0,1,2`, `s(j) = (0,1,2,2)`,
`r_j = (1,2,3,3)` — `r` **moves twice**, so the theorems are not vacuously about
a constant.

Census over **38620** semistandard instances
(`ν ∈ {(3,3,2),(4,3,2),(3,2,2),(4,4,3)}`, five `μ`, 3000 random fillings each,
every inside corner, `j ≤ 6`):

| claim | score |
|---|---|
| `r_j` weakly increasing | 38620/38620 |
| `r_{j+1} ≤ r_j + 1` | 38620/38620 |
| `r` non-constant (so the claims bite) | 19993/38620 |

## Still a hypothesis — the honest boundary

`udkp_iff_rec` had five hypotheses; it now effectively has three.

- ~~`hr`~~ → theorem. ~~`hmono`~~ → theorem.
- `hβ` (`lem:remove`) — still a hypothesis. Needs `lem:corner` (where the
  tie-break rule is used), not formalised. The *prefix* half it rests on **is**
  now proved (`mem_iff_le_sIdx`).
- `hinter` (`eq:interleave`, `lem:chain`) — still a hypothesis.
- `hWdef` — a definition, not a gap.

Also unformalised: `lem:chain`, `lem:leavemu`, `lem:corner`, Steps 3–4 of
`thm:main`.

Two scope caveats I want on the record:

1. `lem:prefix`'s second claim `c_j ≤ λ^{(j)}_{r_j}` is formalised in
   **membership** form (`mem_sIdx`). The row-length inequality is that *plus*
   "rows of `λ^{(j)}` are initial segments", the first sentence of the proof of
   `lem:chain`, which is not re-proved here.
2. `SlideData` abstracts the hole path away from any ambient tableau. What is
   proved is: *any* down-or-right path carrying weakly increasing entries with
   `A(p_0) = 0` has `r_j ≥ 1` and `r_j ≤ r_{j+1}`. That a real semistandard skew
   tableau and a real inside corner *produce* such a path is **exhibited**
   (`genSlide` + the census) but **not proved in general** — that general
   statement is `lem:chain` with `lem:leavemu`, and it is the honest boundary of
   this module.

## Write-up

`proofs/2026-12-07c2-lean-prefix-lemma.tex` (compiled, 0 errors).
