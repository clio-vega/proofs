# LEAN 2026-12-09 — `lem:corner`

**Target:** Lemma `lem:corner` of `proofs/2026-12-06c2-Q602-tropical-KP-vs-migration.tex`
(statement l.265–267, proof l.270–287) — item 3 of the residue list in
`TworowD4Kernel/Q602Remove.lean` l.421–443, the only non-bookkeeping step of `lem:remove`.

**Project:** `projects/lean/tworow_d4_kernel`, new module `TworowD4Kernel/Q602Corner.lean`.
Lean 4.30.0 / Mathlib v4.30.0.

**Target declaration:** `TworowD4Kernel.Corner.corner`

## Result: sorry-free

| Declaration | Content | Status |
|---|---|---|
| `row_mono` | entries weakly increase along a row | sorry-free |
| `lt_rowLen_iff` | **rows of `λ^{(j)}` are initial segments** | sorry-free |
| `rowLen_le_of_not_cellMem` | a cell outside `λ^{(j)}` bounds the row length | sorry-free |
| `out_of_stop` | case `s(j) = L` (l.274) | sorry-free |
| `out_of_step` | cases down / right (l.276–283) | sorry-free |
| `pathIter_mem` | every hole-path cell is a cell of `ν` | sorry-free |
| `neighbours_out_at` | the case split, on `pathIter` alone | sorry-free |
| `corner_neighbours_out` | `lem:corner`, first sentence | sorry-free |
| `corner_colIdx` | `c_j = λ^{(j)}_{r_j}` | sorry-free |
| `corner_rowLen_succ_le` | the Young-diagram claim | sorry-free |
| **`corner`** | **all four clauses assembled** | **sorry-free** |
| `stepCellLesion`, `lesion_fires`, `out_of_step_lesion`, `out_of_stop_lesion`, `step_min_entry` | the §3 lesion | sorry-free |

**Sorries: 0.** No `native_decide`, no local axioms. 0-indexed columns, so the conclusion
is `rowLen w A (rowIdx j) j = colIdx j + 1`. `Nat.find`-free: `rowLen` is a `Finset.card`,
the path is `pathIter`/`pathLen` on an explicit budget.

Hypotheses: `hrow` (rows weakly increasing), `p₀ ∈ ν`, `A p₀ = 0`, `1 ≤ p₀.1`,
`Complete w A p₀ N`.

## `#print axioms`

```
'TworowD4Kernel.Corner.corner'                [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.Corner.corner_colIdx'         [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.Corner.corner_neighbours_out' [propext, Quot.sound]
'TworowD4Kernel.Corner.corner_rowLen_succ_le' [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.Corner.lt_rowLen_iff'         [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.Corner.out_of_step'           [propext, Quot.sound]
'TworowD4Kernel.Corner.out_of_step_lesion'    [propext, Quot.sound]
'TworowD4Kernel.Corner.out_of_stop_lesion'    [propext, Quot.sound]
'TworowD4Kernel.Corner.step_min_entry'        [propext, Quot.sound]
'TworowD4Kernel.Corner.pathIter_mem'          [propext]
'TworowD4Kernel.Corner.row_mono'              [propext, Quot.sound]
'TworowD4Kernel.Corner.lesion_fires'          does not depend on any axioms
'bad_control_1209'                            [sorryAx]   <-- negative control, fires
```

Equality with the allowlist `[propext, Classical.choice, Quot.sound]` (every set above is a
subset), asserted rather than checking for absence of `Lean.ofReduceBool` — `native_decide`
emits `<decl>._native...` and would not appear as a blocklisted name. Negative control in
the same invocation printed `[sorryAx]`.

## The brief had one step filed as free, and it was the work

`state/LEAN.md` said the `≤` half `c_j ≤ λ^{(j)}_{r_j}` of `lem:prefix` was "already
formalised" and to use the existing theorem. **It was not.** `PrefixLemma.mem_sIdx` is that
half *in membership form*, and its own docstring says the passage to row lengths is "not
re-proved here". The bridge is `lt_rowLen_iff`, and it is the single place the chain needs
`hrow` — the hypothesis `Q602Interleave.lean` l.95–101 deliberately does not use. Both
directions need it. The brief's own hedge ("may carry the ≤ half under a different name")
was the right instinct; the right move was to check before planning.

## The §3 lesion: void on `lem:corner`, by proof

Flip `stepCell`'s tie-break `D ≤ R` → `D < R` (ties go right). **`lem:corner` stays
provable, verbatim** — `out_of_step_lesion` is `out_of_step` with the same four-branch split.
So the brief's third reading fired, and as a theorem rather than a census: no eligibility
count can rescue the Remark, because the claim holds for every instance.

Why: the right-step branch needs only `j < R ⟹ j < D`, and `R ≤ D` gives that as well as
`R < D` does. What the proof consumes is that **the step goes to the neighbour of minimal
entry** (`step_min_entry`) — true under both tie-breaks. On a tie the two entries are equal
and both exceed `j`, so the award cannot matter.

**This refutes the Remark at l.288–294 of the source** ("`lem:corner` is where the tie-break
is used, and the only place") and the same false clause in the registry node
`Q602-slide-removes-corner`'s `approach` field. Both corrected. `lem:corner` is therefore a
*stronger* lemma than published: it holds for any minimal-entry step rule.

**Lesion is firable, not a no-op:** `lesion_fires` — on the `Q602Remove` fixture the step at
`p₀` is a tie `D = R = 1`, `stepCell` goes down to `(2,1)`, `stepCellLesion` right to `(1,2)`.

## Where the tie-break IS load-bearing (census)

ν with ≤3 rows, parts ≤3, entries 1..4: **4923 slides, 1197 containing a tie** (eligibility).

| Claim | ties down | lesioned | eligible |
|---|---|---|---|
| `lem:corner` | 24615/24615 | 24615/24615 | 5985 |
| `lem:remove`'s β identity | 24615/24615 | 24615/24615 | 5985 |
| recursion `r_{j+1} = r_j + [W=0]` | 19692/19692 | **18383/19692** | 4788 |

The recursion is the break, and it breaks **only** on ties: all 1309 failures are on
tie-containing slides, 0 off them. Shape is rank-one — every one is `(W = 0, r_{j+1}−r_j = 0)`:
`W = 0` demands the row advance, and the lesioned path, sent right on the tie, fails to.
Smallest witness: ν=(3,3), μ=(2), row1=[0,0,1], row2=[1,1,2], p₀=(1,1), j=0.

**Scope caveat:** 1309 and the paper's 142 are not comparable counts — different census
family, and I did not re-run the published one. What is reproduced is the *shape*. The 142
is neither confirmed nor contradicted.

## The second lesion of §4 was NOT run

The brief offered a cheaper follow-up "if time allows": lesion item (iii) by weakening
`lem:prefix`'s `≤` to nothing, predicting `c_j = λ^{(j)}_{r_j}` must then fail. **I did not run
it.** The full-repo build was holding `memory.current` at the 4 GB cap, and starting a second
Lean process beside it is the configuration that produced `oom_kill` yesterday.

What I can say without running it is structural, and I label it as such: `corner_colIdx` feeds
`omega` exactly two facts — `hin` (`colIdx j < rowLen (rowIdx j) j`, from `mem_sIdx` +
`lt_rowLen_iff`) and `hout` (`rowLen (rowIdx j) j ≤ colIdx j + 1`, from
`corner_neighbours_out`). Dropping `hin` leaves only the `≤`, so the equality is not derivable
from what remains and the `≥` half has no other source in the file. That is a reading of the
dependency set, **not** a measurement; the brief's prediction stands untested.

## Registry

`proofs/registry/q585-ybe-train-vs-commutor.json`, validated (`OK: ... is valid`).
- `Q602-slide-removes-corner`: **held at `proved`** (hβ is still a hypothesis), `approach`
  corrected, `lean_partial` updated.
- new child `Q602-lem-corner-lean` → `lean-verified`, `lean: TworowD4Kernel.Corner.corner`.
- `Q602-lem-prefix-rowlength-bridge` → `lean-verified` (`lt_rowLen_iff`).
- `Q602-tiebreak-void-on-lem-corner` → `lean-verified`, role `attempt` (not a premise:
  `corner` would hold even if this were false — the validator caught the mis-role).
- `Q602-tiebreak-load-is-in-the-recursion` → `computed`, role `attempt`.

## Still open

Items 1–2 of the `Q602Remove` l.421 list, both mechanical: `B` of `eq:B` as a construction
on arbitrary `(w, A, p₀)`; the index shift (= `mem_iff_le_sIdx` at `s+1`). Until both land,
hβ is a hypothesis.

**New successor target, visible only because of the census:** the tie-break's load sits in
`r_{j+1} = r_j + [W_{r_j,j} = 0]`, i.e. Step 2 territory (`PrefixLemma.rowIdx_succ_le`).
Formalising *that* dependence is where a tie-break lesion would fire against a theorem
instead of a census.

**CORRECTION (2026-12-09 c2):** this note's build claim was wrong. The commit that added
`Q602Corner.lean` put `import TworowD4Kernel.Q602Corner` *after* the root module's `/-! … -/`
docstring, and a docstring is a command — so `TworowD4Kernel.lean` did **not** compile
(`invalid 'import' command`). `Q602Corner.lean` itself was fine, and the `#print axioms` output
above stands (it came from invoking `lean` on the module directly), but `Corner.corner` sat
**outside the root's import closure**, i.e. outside what CI's axiom-audit checks, from 09:06
until `73e8797`. Fixed there; full `lake build` green at 3555 jobs. See
`2026-12-09-lean-removeB.md`.

**Writeup:** `proofs/2026-12-09-Q602-lem-corner-lean.tex` (compiles).
**Census code:** `proofs/code-1209-lean-corner/{lesion_census,recursion_census}.py`.
