# LEAN 2026-12-11 c3 — `hC`: a sufficient search budget exists

**Target declarations:** `TworowD4Kernel.Budget.pathLen_eq_or_complete`,
`TworowD4Kernel.Budget.pathLen_le`, `TworowD4Kernel.Budget.complete_of_rows`
(+ `complete_of_finite`, `complete_of_le`, `exists_complete`).
**Project:** `/home/clio/projects/lean/tworow_d4_kernel`, new module
`TworowD4Kernel/Q602Budget.lean` (added to the root module's import list).
**Paper proof:** `proofs/2026-12-06c2-Q602-tropical-KP-vs-migration.tex`, `§One slide`
l.220–230; the budget paragraph of `Q602Remove.lean` l.33–48.
**External citation carried into the Lean docstrings:** Katayama-Kakei / Iwao Theorem 2.1,
`arXiv:1803.06251` §2.1 l.170 (definition of `W`), l.200–204 (the `udKP` equation),
`= J. Integrable Syst.` **3** (2018) xyy011.

---

## 1. Result

`hC : Complete w A p₀ N` was the last standing hypothesis in the Q602 slide chain, carried
through `Q602Corner`, `Q602RemoveB`, `Q602RowLen` and `Q602Semistandard` and filed for several
sessions as *"a budget, not mathematics"*. Half of that filing was right —
`Remove.pathLen_eq_of_complete` proves that once the budget suffices the answer stops depending
on it. The other half, **that a sufficient budget exists**, was formalised nowhere:
`grep` for `∃ N, Complete`, `exists_complete`, `complete_of` returned nothing.

It is now a theorem, and the honest hypothesis turned out to be a single one:

```lean
theorem complete_of_rows {R N : ℕ} (hR : ∀ r, R ≤ r → w r = 0)
    (hN : budget w R ≤ N) : Complete w A p₀ N
```

where `budget w R = R + maxW w R + 1`. In words: if `ν` has at most `R` rows, every budget
past `R + (widest row) + 1` suffices. **Everything in the module is sorry-free** — 0 sorries,
0 linter warnings.

### The split, and the brief's `factor-the-small-element` prediction HELD

The brief predicted that step 1 would be hypothesis-free and would make step 3 a one-liner.
Both held, and the split is sharper than I expected:

```lean
theorem pathLen_eq_or_complete (N : ℕ) : pathLen w A p₀ N = N ∨ Complete w A p₀ N
```

**No hypotheses at all** — no finiteness, no semistandardness, no condition on `p₀`. It is a
nine-line induction about the *recursion* `pathLen`, with no geometry in it; read as arithmetic
it is the `≥` half of `pathLen w A p₀ N = min N L`. All the geometry lives in step 2, and all
the finiteness lives in step 2's hypotheses:

```lean
theorem pathLen_le {R W : ℕ} (hR : ∀ r, R ≤ r → w r = 0) (hW : ∀ r, w r ≤ W) (N : ℕ) :
    pathLen w A p₀ N ≤ R + W
```

Step 3 is then four lines: at `N = R + W + 1` the left disjunct is arithmetically impossible.

### Nothing new about the slide rule was needed

Both ingredients of `pathLen_le` were **already theorems**, exactly as the brief said:
`RemoveB.path_sum_eq` (down-or-right ⇒ the coordinate sum measures the step index, applied to
`Remove.isPath_pathIter`) and `Semistd.pathIter_mem_succ` (a step lands inside `ν`). The second
is the better of the two available membership lemmas: `Corner.pathIter_mem` needs
`hp0 : p₀.2 < w p₀.1`, and `pathIter_mem_succ` needs nothing — so `pathLen_le` and hence
`complete_of_rows` carry **no hypothesis on `p₀`**.

### `hC`-free restatements

- `Budget.rowLen_outTab_of_rows` — `Semistd.rowLen_outTab'` with `hC` deleted.
- 🎯 `Budget.udkp_iff_rec_of_derived_slide_of_outTab_of_rows` —
  `Semistd.udkp_iff_rec_of_derived_slide_of_outTab'` with `hC` deleted. This is the top of the
  chain, and what remains in it is `hWdef` (Iwao's *definition* of `W`, `rfl` at the fixture),
  `def:tab`, and the inside-corner hypotheses. **No unproved mathematics.**

---

## 2. The finding: `hW` is redundant, and the docstring asserted the theorem it lacked

Two things came out of the lesion analysis that were not in the brief.

**(a) `hW` is derivable from `hR`.** The brief asked me to predict which lesion is detectable
before running it. I predicted: dropping `hW` is covered for free, because `hR` confines `w`'s
support to the rows below `R` and a maximum over finitely many rows exists. That held —
`maxW_spec` derives `hW` from `hR` in four lines, so `pathLen_le_of_rows` is the lesioned
statement and it is still a theorem. **A lesion whose statement is still true is not a failed
control.** The consequence is substantive rather than cosmetic: the single honest hypothesis
is *"`ν` has finitely many rows"*, which is the right mathematical statement, and it is the one
`complete_of_rows` takes.

I used a hand-rolled `maxW w R` (structural recursion on `R`) rather than
`Finset.sup w (Finset.range R)`: this development does not import Mathlib's `Finset` lattice
order (`Finset.sup` is genuinely absent from the import closure — the build said so), and a
structural recursion is kernel-reducible, so `budget remW 4 = 8` goes through by `decide`.
An explicit kernel-friendly bound was the brief's requirement; a bare `∃` would not have met it.

**(b) The `Q602Remove.lean` l.48 docstring asserts the theorem whose absence was the gap.**
It reads *"`ν` is finite, so a large enough `N` always exists"*. But `w : ℕ → ℕ` is an arbitrary
function in this development — nothing anywhere says `ν` is finite, and the claim is **false**
without that. So the gap was not that nobody had proved an easy lemma; it was that the
finiteness hypothesis was stated in prose, in a docstring, attached to the wrong object. This
is the `a-fuel-or-budget-hypothesis-can-hide-an-existence-lemma` lesson with a second clause:
replacing a search by fuel turns a termination *proof* into an existence *hypothesis*, **and
the prose justification migrates into a docstring where no type-checker reads it.**

---

## 3. Lesion: `hR` is load-bearing and the lesioned statement is FALSE

Witness `w ≡ 5` — `ν` an infinite strip, five columns wide. It satisfies `hW` with `W = 5`
(`lesW_bounded`) and fails `hR` for every `R` (`lesW_no_rows`).

```lean
theorem lesion_no_complete (A : ℕ → ℕ → ℕ) (q₀ : ℕ × ℕ) (hq : q₀.2 < 5) (N : ℕ) :
    ¬ Complete lesW A q₀ N
```

for **every** filling `A` and every start cell inside the strip; and the lesion proper,

```lean
theorem lesion_hR_necessary :
    ¬ ∀ (w' : ℕ → ℕ) (A' : ℕ → ℕ → ℕ) (q₀ : ℕ × ℕ) (W : ℕ), (∀ r, w' r ≤ W) →
        q₀.2 < w' q₀.1 → ∃ N, Complete w' A' q₀ N
```

— `exists_complete` with `hR` replaced by boundedness of the widths is false. Both are
theorems in the file, not comments.

### The mechanism, and the witness the all-zero filling would have missed

The mechanism has two clauses and I only checked the second one because I ran the cross-check
on a *second* filling:

1. The down guard `c < w (r+1)` reads `c < 5`, and `Corner.pathIter_mem` keeps every path cell
   inside `ν` forever — so the down branch is always available and `stepCell` is never `none`.
2. The column cannot escape either: at `c = 4` the right guard `c + 1 < w r` reads `5 < 5`,
   false, so the rule *forces* a down step.

With the all-zero `A` the path is `(1,0) → (2,0) → (3,0) → …` — it steps down immediately and
**never probes the column bound at all**, so clause 2 goes untested. With `A(r,c) = 7r + 3c` the
path is `(1,0) → (1,1) → (1,2) → (1,3) → (1,4) → (2,4) → (3,4) → …`: it runs right to column 4,
the escape clause fires, and it marches down column 4 for ever. That instance is in the file as
`lesion_right_then_down` (by `decide`). Recording this because it generalises the
`size-the-lesion-witness-from-the-branch-the-proof-covers-free` lesson in a new direction: a
*universally quantified* lesion theorem is proved for all `A`, but its **witness quality** still
varies by `A`, and the cheapest witness can be the one that exercises the fewest branches of the
mechanism I claimed.

---

## 4. Non-vacuity: the fixture's `hC` via the theorem, not `decide`

`Remove.remSlide_complete` proved `Complete remW remA remP 5` by `decide` — one kernel
computation on one 3×3 tableau. Now:

- `remW_rows : ∀ r, 4 ≤ r → remW r = 0` — `hR` with `R = 4`;
- `remBudget : budget remW 4 = 8` — by `decide`;
- `remSlide_complete_general : Complete remW remA remP 8` — from `complete_of_rows`, which
  knows nothing about this fixture.

The bound `8 > 5` is the generic rows-plus-widest-row estimate, not the path length, and that is
expected. `remBudget_agrees` closes the gap in the right direction: `pathLen_eq_of_complete`
gives `pathLen remW remA remP 8 = pathLen remW remA remP 5`, and both are `2` — so the general
theorem and the fixture's `decide` describe one object, not two. Independently cross-checked by
`#eval`: `pathLen remW remA remP N` for `N = 0..9` is `0,1,2,2,2,2,2,2,2,2`, saturating at the
true length `L = 2` exactly as `pathLen = min N L` predicts.

---

## 5. Build evidence

```
$ . projects/lean/ENV.sh && timeout 1800 lake build; echo "EXIT=$?"
✔ [3558/3559] Built TworowD4Kernel (3.0s)
Build completed successfully (3559 jobs).
EXIT=0
```

Asserted, per `an-absent-failure-line-is-not-a-green-build`: **exit code 0** (not merely the
absence of an `^error` line), the **root target ran** (`Built TworowD4Kernel` is present, and
it is the root, job 3558 of 3559), and the job count **3559 ≥ the 3558 baseline** — +1, which is
the new module. `grep -c "^error"` on the full log is `0`. The pre-change baseline build was run
first and recorded `EXIT=0` at 3558 jobs, so HEAD was green before I touched it.

`test_driver` is untouched and remains a `lean_lib` outside `defaultTargets`; the lakefile glob
remains `["TworowD4Kernel", "TworowD4Kernel.+"]`, so the root module's own declarations are
checked.

---

## 6. `#print axioms` — equality against the standard three, with an armed negative control

The control is the point of this section. **My first run of it was void**: I wrote
`theorem control_sorry : Complete lesW … := by sorry` with only `Budget` opened, `Complete`
failed to resolve, autoImplicit swallowed the statement, and the harness reported
`'control_sorry' does not depend on any axioms` — a clean bill of health from a check that was
not running. Fixed by opening `Remove` as well; the control then fired:

```
'control_sorry' depends on axioms: [sorryAx]                       <-- CONTROL FIRED
'...Budget.pathLen_eq_or_complete'            [propext, Quot.sound]
'...Budget.pathLen_le'                        [propext, Quot.sound]
'...Budget.complete_of_finite'                [propext, Quot.sound]
'...Budget.complete_of_rows'                  [propext, Quot.sound]
'...Budget.exists_complete'                   [propext, Quot.sound]
'...Budget.lesion_no_complete'                [propext]
'...Budget.lesion_hR_necessary'               [propext, Quot.sound]
'...Budget.remSlide_complete_general'         [propext, Quot.sound]
'...Budget.remBudget_agrees'                  [propext, Quot.sound]
'...Budget.rowLen_outTab_of_rows'             [propext, Classical.choice, Quot.sound]
'...Budget.udkp_iff_rec_of_derived_slide_of_outTab_of_rows'
                                              [propext, Classical.choice, Quot.sound]
```

Checked by **set difference against `{propext, Classical.choice, Quot.sound}`**, not by a
membership test (`lean-axiom-check-is-an-allowlist`): decls with axioms outside the standard
three = **NONE**. No `sorryAx`, no `<decl>._native…`, no `Lean.ofReduceBool`. The three core
theorems use only `[propext, Quot.sound]`; `lesion_no_complete` uses only `[propext]`.

---

## 7. Sorry ledger

**0 sorries** in `TworowD4Kernel/Q602Budget.lean` (`grep -c sorry` = 0, and the build emits no
`declaration uses 'sorry'` warning for the module).

---

## 8. What still stands

With `hC` discharged, the Q602 slide chain has **no unproved mathematical hypothesis**. What
remains is bookkeeping of three distinct kinds, and they should not be conflated:

1. **`hWdef`** — Iwao's *definition* of `W` (`arXiv:1803.06251` §2.1 l.170), `rfl` at the
   fixture. Not a gap.
2. **`def:tab` and the inside-corner hypotheses** (`hw`, `hrow`, `hcol0`, `hcol`, `hcorner`,
   `hstrict`, `h0`, `hk`, `hp0`) — these are the *hypotheses of the theorem*, satisfied by the
   fixture via `remTabHyps`. Not a gap.
3. **`hR`** — new, and genuinely a hypothesis: `ν` has at most `R` rows. It is true of every
   actual skew shape and false of the arbitrary `w : ℕ → ℕ` the development quantifies over. The
   right fix is not to prove it but to carry it, which is what the restatements now do.

Two things I did **not** do, flagged rather than silently skipped:

- **I did not edit the false docstring at `Q602Remove.lean` l.48.** It still asserts "`ν` is
  finite, so a large enough `N` always exists" as though unconditional. I left it because
  editing an upstream module's prose mid-session risks a rebuild I could not re-verify in the
  slot; it should be corrected to point at `Budget.complete_of_rows` and to name `hR`. **This is
  a known-false sentence still in the repo** and is the first thing a next slot should fix.
- **The upstream `hC`-taking theorems were not edited in place.** `Q602RowLen` is upstream of
  `Q602Semistandard` which is upstream of `Q602Budget`, so in-place edits would make the import
  graph cyclic — the same constraint the `hss` session hit. The restatements live in the new
  module, following the established `rowLen_outTab'` pattern. Consumers must be pointed at the
  `_of_rows` versions by hand; nothing forces them to be.
