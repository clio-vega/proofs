# LEAN 2026-12-09 c2 — `lem:remove`, items 1–2 (the construction `B` and the index shift)

**Target:** items **1 and 2** of the residue list at `TworowD4Kernel/Q602Remove.lean`
l.421–443, i.e. the two steps of Lemma `lem:remove` (statement l.296–301, proof l.303–318 of
`proofs/2026-12-06c2-Q602-tropical-KP-vs-migration.tex`) that my own file grades as
*mechanical*. Context: Katayama–Kakei / Iwao Theorem 2.1, `arXiv:1803.06251` §2.1
l.200–204 (the `udKP` equation), l.207–218 (the statistic `F`).

**Project:** `projects/lean/tworow_d4_kernel`, new module `TworowD4Kernel/Q602RemoveB.lean`
(349 lines). Lean 4.30.0 / Mathlib v4.30.0.

## Why this and not `lem:corner`

`state/LEAN.md` names `lem:corner` as the target and `983e6db` as HEAD. **Both were stale by
the time this session started.** HEAD was `b3a6531`; `lem:corner` had been closed sorry-free
at 09:06 this morning as `TworowD4Kernel.Corner.corner`, with the §3 tie-break lesion run
(see `2026-12-09-lean-corner.md`). The brief's own §0 prescribes the fallback: *"If `lem:corner`
lands and there is time left, do 1–2."* So items 1–2 are the session target, and I did not
re-derive item 3.

## Result: sorry-free, 0 sorries

| Declaration | Content | Status |
|---|---|---|
| `path_sum_eq` | each step raises `r + c` by exactly one | sorry-free |
| `path_inj` | **the hole path visits each cell at most once** | sorry-free |
| `IsPathCell` | the decidable predicate "`x` is a path cell" | definition |
| `outTab` | **`B` of `eq:B`** — item 1 | definition |
| `outWidth` | **`ν' = ν ∖ {p_L}`** — item 1 | definition |
| `isPathCell_pathIter`, `exists_of_isPathCell` | `IsPathCell` is what it says | sorry-free |
| `outTab_eq` | `outTab` read on a cell, not a split pair | sorry-free |
| `outTab_pathIter` | `B(p_s) = A(p_{s+1})`, middle clause of `eq:B` | sorry-free |
| `outTab_off` | `B(x) = A(x)` off the path, first clause | sorry-free |
| `pathLen_col_succ` | **`p_L` is the last cell of its row** | sorry-free |
| `cellMem_pathIter` | bridge `cellMem` (cell-indexed) ↔ `mem` (path-indexed) | sorry-free |
| `outWidth_at_pathLen`, `lt_outWidth` | `ν ∖ {p_L}` only shortens that one row | sorry-free |
| **`cellMem_outTab_pathIter`** | **item 2: `p_s ∈ λ^{(j)}(B) ⟺ s+1 ≤ s(j)`** | **sorry-free** |
| `cellMem_outTab_pathLen` | `p_L ∉ λ^{(j)}(B)` (l.316–317's parenthesis) | sorry-free |
| `cellMem_outTab_off` | `λ^{(j)}(B) = λ^{(j)}(A)` off the path (l.303–305) | sorry-free |

`Nat.find`-free throughout: `IsPathCell` is a `List.range` scan of the budgeted prefix,
`rowLen` is a `Finset.card`, the path is `pathIter`/`pathLen` on an explicit budget `N`.
No `native_decide`, no local axioms.

Hypotheses of `cellMem_outTab_pathIter`: `p₀ ∈ ν`, `A p₀ = 0`, `1 ≤ p₀.1`,
`Complete w A p₀ N`, and `(slideOf w A p₀ N h0 hk).Semistandard`. Semistandardness enters
**only** through `PrefixLemma.SlideData.mem_iff_le_sIdx`, i.e. through the *prefix* claim of
`lem:prefix` — which is where the paper uses it too (l.310–314 cites `lem:prefix` for exactly
this step). That is a match between the formal and the paper dependency sets, not a new
assumption.

## `#print axioms`

```
'TworowD4Kernel.RemoveB.cellMem_outTab_pathIter' [propext, Quot.sound]
'TworowD4Kernel.RemoveB.outTab_pathIter'         [propext, Quot.sound]
'TworowD4Kernel.RemoveB.outTab_off'              [propext]
'TworowD4Kernel.RemoveB.pathLen_col_succ'        [propext, Quot.sound]
'TworowD4Kernel.RemoveB.cellMem_outTab_off'      [propext, Quot.sound]
'TworowD4Kernel.RemoveB.cellMem_outTab_pathLen'  [propext, Quot.sound]
'TworowD4Kernel.RemoveB.path_inj'                [propext, Quot.sound]
'TworowD4Kernel.RemoveB.lt_outWidth'             [propext, Quot.sound]
'bad_control_1209b'                              [sorryAx]   <-- negative control, fires
```

Every set is a **subset** of the allowlist `[propext, Classical.choice, Quot.sound]` —
asserted as equality-with-the-allowlist rather than as absence of `Lean.ofReduceBool`, since
`native_decide` would emit `<decl>._native...` and never appear on a blocklist. Negative
control in the same invocation printed `[sorryAx]`, so the checker was live.

## The one thing "mechanical" was hiding: `B` is local, and `eq:B` does not look it

`eq:B` sets `B(p_s) = A(p_{s+1})` — a rule stated in terms of *the successor along the path*,
which reads like global data and is why I had filed item 1 as needing "the decidable predicate
`x` is a path cell" plus machinery. It needs much less than that. `pathIter`'s own defining
equation is `p_{s+1} = (stepCell w A p_s).getD p_s`, so on a path cell

> `B(x) = A((stepCell w A x).getD x)`

which reads **only `x`**. `outTab` is that one line, and `outTab_pathIter` is proved by
`rw [pathIter]` — the successor clause of `eq:B` is definitionally the step rule. The only
genuinely global input left is membership in the path, and that is `IsPathCell`.

So item 1's real content was not the construction; it was `pathLen_col_succ` — that `p_L` is
the **last cell of its row**, which is what makes `ν' = ν ∖ {p_L}` a Young diagram at all. The
paper asserts it in a subordinate clause ("`p_L` is the last cell of its row, since the slide
stops only when `(r,c+1) ∉ ν`", `Q602Remove.lean` l.425–427). It is a four-branch case split
on `stepCell` against `Complete`, and it is the only place the `+∞`-outside-`ν` convention is
load-bearing in this file.

## A fact the paper proof never states, and item 2 cannot do without

`lem:remove` concludes `λ^{(j)}(B) = λ^{(j)}(A) ∖ {p_{s(j)}}` — a statement about *removing one
cell*. That is only well posed if the path visits `p_{s(j)}` once: if the path could revisit a
cell, "`p_s = p_{s(j)}`" would not force `s = s(j)` and the index shift would not pin down which
cell leaves. The paper never says this, because on paper it is invisible — a down-or-right path
obviously cannot return.

Formally it needs a measure, and the clean one is the coordinate sum: `path_sum_eq` says every
step raises `r + c` by exactly `1`, so `(p t).1 + (p t).2 = (p s).1 + (p s).2 + (t - s)`, and
`path_inj` follows by `omega`. This is **not** a gap in the paper proof — it is a step the
paper is entitled to leave implicit — but it is the one load-bearing fact in items 1–2 that was
nowhere in my residue list, and the list called both items mechanical partly because it had not
been noticed. Worth recording as the shape of the error: *"mechanical" was a judgement about the
steps I had enumerated, and the enumeration was incomplete.*

`path_sum_eq`/`path_inj` are stated for an arbitrary `PrefixLemma.IsPath`, so they are available
to every `SlideData`, not only the derived one.

## What is still open — `hβ` is still a hypothesis

All three items of the `Q602Remove` l.421 list are now Lean-verified. **`hβ` is nevertheless
not proved, and `Q602-slide-removes-corner` does not move.** The reason is specific, and I want
it on the record rather than discovered again next session:

The three items give `lem:remove`'s **set-level** equality, cell by cell:
`λ^{(j)}(B)` agrees with `λ^{(j)}(A)` off the path (`cellMem_outTab_off`), contains exactly
`p_0, …, p_{s(j)-1}` among path cells (`cellMem_outTab_pathIter`), and omits `p_L`
(`cellMem_outTab_pathLen`). What `hβ` needs is the **counting** consequence that `lem:remove`
displays,

  `β^{(j)}_i = α^{(j)}_i − [r_j = i]`  and  `F_{i,j}(B) = F_{i,j}(A) − [r_j ≤ i]`,

i.e. `rowLen (outWidth …) (outTab …) i j = rowLen w A i j − [r_j = i]`. That is a `Finset.card`
identity over `Finset.range (w i)`, and it is the step where `Corner.corner` is consumed —
`corner_colIdx` (`c_j = λ^{(j)}_{r_j}`) is what says the removed cell is at the *end* of row
`r_j`, hence that the row length drops by exactly one rather than that some interior cell
vanishes. The paper compresses this to "follow by counting, using `lem:corner` for the row of
the removed cell" (l.317–318).

So the residue list has shifted rather than emptied, and the honest next item is a single named
lemma: **`rowLen_outTab`**, the counting step. It is not in the l.421 list because that list
enumerated the inputs to `lem:remove`, not the assembly. I did not start it: with the set-level
equality landing at the end of the slot, beginning a `Finset.card` argument would have produced
a sorry, and a sorry is a bookmark, not a result.

Cross-check against the other direction of the same trap: the l.421 list was *right* that items
1–2 are mechanical — they took one session slot with no mathematical surprise. It was wrong
that finishing them finishes `hβ`.

## Registry

`proofs/registry/q585-ybe-train-vs-commutor.json`.
- new child `Q602-lem-remove-items-12-lean` → `lean-verified`,
  `lean: TworowD4Kernel.RemoveB.cellMem_outTab_pathIter`.
- `Q602-slide-removes-corner`: **held at `proved`**, `lean_partial` updated to record that all
  three l.421 items are verified and that the open step is now `rowLen_outTab`.

**Build:** `lake build` green, 0 sorries in `Q602RemoveB.lean`. Module added to the root
`TworowD4Kernel.lean` (so it is in the import closure the CI axiom-audit follows — a module
outside that closure is unchecked).

## Correction to this morning's session: HEAD's root-module build was red

`2026-12-09-lean-corner.md` reports `lake build` green at HEAD `b3a6531`. **It was not.**
Commit `b3a6531` appended

```
import TworowD4Kernel.Q602Corner
```

to `TworowD4Kernel.lean` *after* the module's trailing `/-! … -/` docstring. A module
docstring is a **command**, so an `import` following it is rejected:

```
error: TworowD4Kernel.lean:146:0: invalid 'import' command,
       it must be used in the beginning of the file
```

At `983e6db` the file ended at the `-/` on line 145 with no import after it, so the mistake
entered with the corner commit. Fixed here by moving both `Q602Corner` and `Q602RemoveB` into
the leading import block (now lines 125–126).

Nothing about `lem:corner` itself is affected — `TworowD4Kernel/Q602Corner.lean` compiles, and
every `#print axioms` in the morning note was produced by invoking `lean` on that module
directly, which bypasses the root. What was wrong was the *root module*, hence the import
closure, hence — per the standing fact that `axiom-audit` is the only Lean detector in CI and
follows the root's import closure — `Corner.corner` was **outside the audited closure** between
09:06 and now. It is inside it as of this commit.

**How it got through, and the lesson.** My own baseline check at the start of this session was
`timeout 900 lake build`, and I read "no errors in the log" as green. The log also contained
`EXIT=124`: the build had **timed out at 900s before reaching the root module**, which is job
3555 of 3555 and takes 592s on its own. A truncated build log is not a green build, and
"no errors so far" from an unfinished build is exactly the shape of evidence that makes a red
tree look clean. The existing memory entry says a printed "success" line is not sorry-freeness;
this is the neighbouring trap — **an absent failure line is not success either.** Assert on the
exit code, and assert that the root module is among the jobs that ran.

This also means the honest sequencing rule for this repo: the root-module job costs ~10 minutes
on its own, so a session that touches `TworowD4Kernel.lean` must start that build with enough
slot left to see it finish.
