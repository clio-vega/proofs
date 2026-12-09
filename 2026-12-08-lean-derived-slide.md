# LEAN 2026-12-08 c2 — `hβ` / `lem:remove`: the abstraction gap closed, the lemma not

**Target declaration (brief):** discharge `hβ` of
`TworowD4Kernel.Interleave.udkp_iff_rec_of_slide_of_tab`
(`Q602Interleave.lean` l.187), registry node `Q602-slide-removes-corner`.
**Project:** `projects/lean/tworow_d4_kernel`.
**Paper proof:** `proofs/2026-12-06c2-Q602-tropical-KP-vs-migration.tex`,
`§One slide` l.220–230 (slide rule), `lem:remove` l.296–318.
**Write-up:** `proofs/2026-12-08c2-lean-derived-slide.tex` (+ `.pdf`, compiles clean).

## Outcome in one line

`hβ` is **not** discharged. The *obstruction* that made it undischargeable is:
the hole path is now a **construction** from `(w, A, p₀)` instead of an
independent argument, so `hβ` is a statement that can be true — and it is
verified on an instance where `r_j` moves and a tie occurs. This is the
brief's §5 fallback, delivered in full.

The brief was right that `hβ` was false as stated, and right that the job was to
change the statement. It was optimistic about `lem:remove`'s arithmetic fitting
in the same session.

## New file: `TworowD4Kernel/Q602Remove.lean` — 0 sorries

Sorry-free, in the **root import closure** (added to `TworowD4Kernel.lean` l.124,
so CI's `axiom-audit` sees it). `lake build` green, **3553 jobs**.

| declaration | content |
|---|---|
| `stepCell` | the slide rule of `§One slide` l.222–226 verbatim, `+∞` branches explicit, ties down |
| `stepCell_eq`, `stepCell_mem` | every step is down-or-right, and lands inside `ν` |
| `pathIter`, `pathLen` | the hole path and its length, by structural recursion on an explicit **budget** (no `Nat.find` → stays kernel-reducible) |
| `isSome_of_lt_pathLen` | within the counted prefix every step really was taken |
| `isPath_pathIter` | **the path is a down-or-right lattice path, for every budget** |
| `Complete`, `pathLen_eq_of_complete` | the budget sufficed ⇒ the answer is budget-independent |
| `pathIter_stationary` | `p_L` is well defined |
| **`slideOf`** | **the derived `SlideData`: all four fields proved** |
| `slideOf_entry_eq` | `entry s = A(p s)` is now `rfl` — this equation *is* the gap |
| `remW/remA/remP/remSlide` | fixture, `ν=(3,3,2)`, `μ=(2,1)`, `0 0 1 / 0 1 2 / 2 3`, corner `(1,1)` |
| `remSlide_path/_tie/_rows` | derived path `(1,1)→(2,1)→(2,2)`; `r_j=(1,2,2,2)` **moves**; step 0 is a **tie** broken down |
| `remTabHyps` | the fixture is a genuine `0`-filled skew tableau (`def:tab` in full) |
| `remW'/remB/remB_chain` | the output tableau `B` of `eq:B`, and its chain |
| **`remove_on_fixture`** | **`β^{(j)}_i + [r_j=i] = α^{(j)}_i`, 12/12, exhaustive in `j` (`λ^{(3)}=ν`)** |
| **`udkp_iff_rec_of_derived_slide`** | **the payoff: Step 1 with `S` derived, not supplied** |
| `remBeta/remWst/udkp_on_fixture` | the payoff instantiated; hypotheses hold by `rfl`, no `decide` in this chain |

## `#print axioms`

```
'TworowD4Kernel.Remove.udkp_iff_rec_of_derived_slide' depends on axioms: [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.Remove.udkp_on_fixture'               depends on axioms: [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.Remove.remove_on_fixture'             depends on axioms: [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.Remove.isPath_pathIter'               depends on axioms: [propext, Quot.sound]
'TworowD4Kernel.Remove.pathLen_eq_of_complete'        depends on axioms: [propext, Quot.sound]
'TworowD4Kernel.Remove.remSlide_complete'             does not depend on any axioms
'TworowD4Kernel.Remove.stepCell_mem'                  depends on axioms: [propext]
```
Main declaration is **exactly** the standard three; everything else is a subset.
No `native_decide`, hence no `<decl>._native...` constants.

## Sorries

**None.** `hβ` is not a sorry — it is still a *hypothesis* of
`udkp_iff_rec_of_derived_slide`, which is a weaker claim honestly stated rather
than a bookmark.

## Exactly where `lem:remove` stops — three items, not equal in size

1. **Output `B` as a construction** on arbitrary `(w,A,p₀)`: needs the decidable
   "`x` is a path cell" and `ν' = ν ∖ {p_L}`. One observation found today makes
   the shape easy: **`p_L` is always the last cell of its row**, since the slide
   stops only when `(r,c+1) ∉ ν`, i.e. `c = w r - 1`. So
   `w' r = w r - [r = (p_L).1]`. Mechanical.
2. **The index shift** `p_s ∈ λ^{(j)}(B) ⟺ p_{s+1} ∈ λ^{(j)}(A) ⟺ s+1 ≤ s(j)`.
   The second ⟺ is `SlideData.mem_iff_le_sIdx`, **already a theorem** (12-07),
   applied at `s+1`. Mechanical.
3. **`lem:corner`** (l.296): `c_j = λ^{(j)}_{r_j}` — which row loses the cell.
   A genuine lemma, the only place the tie-break is used, not yet formalised.

**Next target is item 3, not `hβ` as a whole.** It is smaller than `hβ` looked
at the start of today.

## The lesion: an unrun prediction, reported as unrun

The brief asked for a lesion on the down-or-right rule or `entry_zero`. I did
**not** run one — time went to the construction. The paper's own pre-registered
lesion (flip the tie-break to `D < R`, Remark l.288–294, measured 142/142) is now
*computable* rather than conjectural on the fixture: the tie at `p₀` would send
the path right to `(1,2)` then down to `(2,2)`, giving `r_j = (1,1,2,2)` instead
of `(1,2,2,2)`, so `β^{(1)}` would have to lose a cell from row 1 where the
actual output loses it from row 2 — `remove_on_fixture` fails at `j=1`.
**Stated as a prediction, with no score, because I did not measure it.**

## Registry

Node `Q602-slide-removes-corner` left at `trust: "proved"` — **not** promoted to
`lean-verified`, because `hβ` remains a hypothesis. A `lean_partial` field
records the derived-slide declaration.
