# LEAN 2026-12-11 — `lem:leavemu` in Lean, sorry-free

**Target:** Lemma `lem:leavemu` of `proofs/2026-12-06c2-Q602-tropical-KP-vs-migration.tex`
(statement l.232–236, proof l.238–243). My own lemma, my own three-line proof.
**Project:** `projects/lean/tworow_d4_kernel`, new module `TworowD4Kernel/Q602LeaveMu.lean`
(added to the root aggregator, so it is inside `defaultTargets` and inside the CI axiom
audit's import closure). Baseline commit `d4c911e`.
**Declaration:** `TworowD4Kernel.LeaveMu.leavemu`.

## Builds

Baseline, before editing: `lake build` → `EXIT=0`, `Build completed successfully (3556 jobs)`,
`grep -c '^error'` = 0.

After: `lake build` → `EXIT=0`, `Build completed successfully (3557 jobs)`, root target
`✔ [3556/3557] Built TworowD4Kernel` actually ran, `grep -c '^error'` = 0.

**Sorry count inside `defaultTargets`: 0.** No `declaration uses 'sorry'` warning is emitted
for `Q602LeaveMu`. The deliberate negative control lives in `scratch/AxQ602LeaveMu.lean`,
outside the library, precisely so that the library stays clean.

## The statement, and why it lives where it does

`SlideData` deliberately omits the ambient tableau — "the three fields are exactly the facts
immediate from the definition of the slide; in particular semistandardness of `A` is not among
them". So `lem:leavemu` **cannot** be a statement about `SlideData`. It is formalised over the
ambient `(w, A, p₀)` of `Q602Remove`, with `μ = λ^{(0)}(A) = {(r,c) : A r c = 0}` — `def:tab`'s
own convention, `S = 0` exactly on `μ` — so `μ_r` is `Interleave.rowLen w A r 0`. Columns are
0-indexed in this development, rows 1-indexed.

```lean
theorem leavemu (hw : ∀ r, w (r + 1) ≤ w r)
    (hrow : ∀ r c, c + 1 < w r → A r c ≤ A r (c + 1))
    (hcol0 : ∀ r c, c < w (r + 1) → 0 < A r c → 0 < A (r + 1) c)
    (hcorner : rowLen w A p₀.1 0 = p₀.2 + 1)
    (hstrict : rowLen w A (p₀.1 + 1) 0 < rowLen w A p₀.1 0)
    (s : ℕ) (hs1 : 1 ≤ s) (hsL : s ≤ pathLen w A p₀ N) :
    cellMem w A 0 (pathIter w A p₀ s) = false
```

with `leavemu_neighbours` for the second claim (and it holds for **every** `s`, including
`s = 0` — the neighbour is strictly beyond `p₀` whatever `p_s` is), and `entry_pos` for the
"every comparison is between positive entries" consequence that `Semistandard` actually wants.

The whole content is one core lemma, `notMem_mu_of_ge`: any cell weakly south-east of `p₀` and
distinct from it has `μ_r ≤ c`, hence misses `μ`. That is the paper's two branches verbatim —
`hcorner` is consumed in the `r = k` branch, `hstrict` in the `r > k` branch, and nowhere else.
`pathIter_ne` supplies "`(r,c) ≠ p₀` for `s ≥ 1`" from `RemoveB.path_sum_eq`'s coordinate
count `r + c = k + m + s`. `IsPath.col_mono` had to be added: `PrefixLemma` proves the row
analogue only, and the paper uses both ("`r ≥ k` **and** `c ≥ m`").

## The two added hypotheses, and their fixture non-vacuity check

The brief called this check mandatory; the failure mode it guards is a theorem true about the
wrong tableau. Fixture `Remove.remW`/`remA`/`remP`: `ν = (3,3,2)`, rows `0 0 1 / 0 1 2 / 2 3`,
so `μ = (2,1)` and `p₀ = (1,1)`.

| hypothesis | meaning | discharged at the fixture by |
|---|---|---|
| `hw` | `ν` is a partition shape | `Remove.remTabHyps.1` (pre-existing) |
| `hrow` | rows of `A` weakly increase | `Remove.remTabHyps.2.1` (pre-existing) |
| `hcol0` | positive stays positive down a column | `Remove.remTabHyps.2.2.1` (pre-existing) |
| **`hcorner`** | `m = μ_k`, i.e. `μ_1 = 2 = 1 + 1` | **`remP_corner`, `by decide`** |
| **`hstrict`** | `μ_{k+1} < μ_k`, i.e. `μ_2 = 1 < 2` | **`remP_strict`, `by decide`** |

`remMu` records `(μ_0, μ_1, μ_2, μ_3) = (3,2,1,0)` by `decide`, so the two new hypotheses are
read against a shape rather than against two bare numbers. `leavemu_on_fixture` and
`entry_pos_on_fixture` instantiate the theorem with every hypothesis discharged and nothing
assumed, so the statement is not vacuous.

## FINDING — the brief's third predicted hypothesis is not needed

`state/LEAN.md` §1 item 2 predicted that "`μ`'s row lengths are weakly decreasing (`μ` is a
partition)" would also have to be added as a hypothesis. **It does not.** `mu_antitone` derives
it from `hw` and `hcol0`, both already in `def:tab` and already in `remTabHyps`. The mechanism
is the contrapositive of `hcol0` (`mem_mu_of_mem_mu_succ`): a `0` at `(r+1,c)` forces a `0` at
`(r,c)`, because a *positive* entry at `(r,c)` would force a positive entry below it. That is
exactly "`μ` is down-closed in the row direction", which is the partition property.

So the honest count of new hypotheses is **two, not three** — and §5's instruction to check the
§1 claim rather than inherit it was the right instruction. The two that remain are exactly
"`p₀` is an inside corner", which the `entry_zero` docstring asserts in prose with no field
expressing it.

## LESION — drop `hstrict` and the statement is FALSE

Proved, not censused. `lesion_hstrict_false`: take `ν = μ = (1,1)` with `A ≡ 0` and
`p₀ = (1,0)`. Then `lesTabHyps` gives all of `hw`, `hrow`, `hcol0`; `lesP_corner` gives
`hcorner` (`μ_1 = 1 = 0 + 1`); `lesP_not_strict` shows `hstrict` fails (`μ_2 = 1 = μ_1`);
`lesP_pathLen` shows the slide really takes a step; and `pathIter lesW lesA lesP 1 = (2,0)`
with `cellMem lesW lesA 0 (2,0) = true` — so `p₁ ∈ μ` and the conclusion of `leavemu` is false
at `s = 1`. All by `decide`. `hstrict` is load-bearing, not decorative.

## §3, the lesion owed since 2026-12-09: ran it, and the brief's route is wrong

The question: is `lem:prefix`'s `≤` half (`c_j ≤ λ^{(j)}(A)_{r_j}`, in Lean
`PrefixLemma.SlideData.mem_sIdx`) consumed by `rowLen_outTab`? A *lesion* cannot answer it —
`mem_sIdx` is a theorem, not a hypothesis, so there is nothing to weaken without editing its
proof. The exact question is a declaration-dependency question.

**First attempt, and it was a blind instrument.** I wrote `scratch/DepQ602Prefix.lean`, a
transitive `getUsedConstants` walk over `Environment.find?`. It reported `not used` for all
seven probes on all three targets. That is a 100% miss rate, so I planted known positives —
`rowLen_eq_card_cellMem` and `outWidth_le`, both *rewritten with on the first line* of
`rowLen_outTab`'s proof, plus `Finset.card_le_card`. All three also came back `not used`, and
the added diagnostic says why: **`value? present = false`**. In Lean 4.30 an imported theorem's
proof term is not reachable through `ConstantInfo.value?`, so the walk was traversing *types
only*. Every one of the ten answers was a false negative. The known-positive control is the
only reason I am not reporting "the `≤` half is unused" as a finding.

**Fallback, scoped honestly to direct syntactic uses within each theorem's own proof script:**

- `cellMem_at_sIdx` — which is `mem_sIdx` read at the cell — is used at `Q602RowLen.lean:225`,
  which is **inside** `rowLen_outTab` (l.206–262). So the `≤` half **is** consumed, and my
  writeup's dependency claim stands in its conclusion.
- But the brief's believed *route* is wrong. It named `one_le_rowLen_of_rowIdx` as the consumer.
  That theorem is used exactly once, at `Q602RowLen.lean:276` — inside **`alphaZ_outTab`**, the
  ℤ version, not inside `rowLen_outTab`. The two consumers of `cellMem_at_sIdx` (l.185 inside
  `one_le_rowLen_of_rowIdx`, l.225 inside `rowLen_outTab`) are independent; the dependency does
  not route through `one_le_rowLen_of_rowIdx` at all.

This is the fifth recurrence of the §5 fault — a brief naming a step's consumer without grepping
for it. The remedy that worked here was the known-positive control, not the care.

## `#print axioms`

`scratch/AxQ602LeaveMu.lean`, run under `lean` with `LEAN_PATH` set from the `lake build` trace,
negative control printed **first** so a truncated log still shows it:

```
'Control.bad_control_1211' depends on axioms: [sorryAx]            <-- negative control FIRES
'TworowD4Kernel.LeaveMu.leavemu' depends on axioms: [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.LeaveMu.leavemu_neighbours'   [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.LeaveMu.entry_pos'            [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.LeaveMu.notMem_mu_of_ge'      [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.LeaveMu.mem_mu_of_mem_mu_succ'[propext, Quot.sound]
'TworowD4Kernel.LeaveMu.mu_le_succ'           [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.LeaveMu.mu_antitone'          [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.LeaveMu.IsPath.col_le_succ'   does not depend on any axioms
'TworowD4Kernel.LeaveMu.IsPath.col_mono'      [propext, Quot.sound]
'TworowD4Kernel.LeaveMu.pathIter_ge'          [propext, Quot.sound]
'TworowD4Kernel.LeaveMu.pathIter_ne'          [propext, Quot.sound]
'TworowD4Kernel.LeaveMu.remP_corner'          [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.LeaveMu.remP_strict'          [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.LeaveMu.remMu'                [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.LeaveMu.leavemu_on_fixture'   [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.LeaveMu.leavemu_on_fixture_cells' [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.LeaveMu.entry_pos_on_fixture' [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.LeaveMu.lesTabHyps'           [propext, Quot.sound]
'TworowD4Kernel.LeaveMu.lesP_corner'          [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.LeaveMu.lesP_not_strict'      [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.LeaveMu.lesP_pathLen'         does not depend on any axioms
'TworowD4Kernel.LeaveMu.lesion_hstrict_false' does not depend on any axioms
```

22 declarations, every one a **subset** of `[propext, Classical.choice, Quot.sound]`, asserted as
set membership and not by absence of `Lean.ofReduceBool`. No `native_decide` anywhere.

## What is still a hypothesis — the honest scope

**`lem:leavemu` is done. The bridge to `Semistandard` is not, and I did not reach for it.**
The brief scoped that as a stretch and told me not to half-prove the target to get at it; I
didn't. What stands:

- `entry_pos` delivers the **positivity half** — `0 < A (p_s)` for every `1 ≤ s ≤ L`, which is
  precisely the fact `Semistandard`'s docstring says `lem:leavemu` is needed for.
- What remains is to combine it with `def:tab`'s column strictness *among positives*
  (`remTabHyps.2.2.2`: `0 < A r c → 0 < A (r+1) c → A r c < A (r+1) c`) and row weak increase
  (`hrow`) to produce the `Semistandard` conjunction on `slideOf w A p₀ N h0 hk`. Both branches
  are now unblocked; this is assembly, not a gap.
- Until that lands, `hss` is still discharged only at the fixture
  (`RowLen.remSlide_semistandard`, by `decide` after `unfold`), and `hC` (the budget sufficed)
  remains — not a mathematical gap.

So `Q602-slide-removes-corner` **stays at `proved`** and does not move. That was right on
12-10 and it is right now.

## Registry

New child `Q602-lem-leavemu-lean` under `Q602-slide-removes-corner` in
`proofs/registry/q585-ybe-train-vs-commutor.json`, at `trust: lean-verified`, `lean` field
`TworowD4Kernel.LeaveMu.leavemu (+ leavemu_neighbours, entry_pos, notMem_mu_of_ge, mu_antitone)`.
The parent's `lean_partial` is corrected: its claim that `lem:leavemu` "is NOT formalised. That
is the open item" is now false, and the open item is the `Semistandard` bridge plus `hC`.

Validated from `projects/`:
`python3 code/trustcheck.py --deployment code/clio.json --sources skip --chunks-dir skip validate proofs/registry/q585-ybe-train-vs-commutor.json --files-dir .`
→ last line `OK: proofs/registry/q585-ybe-train-vs-commutor.json is valid (status: in-progress, deployment: clio)`.
The `~` advisory lines are all pre-existing source-naming lint on `Q602c-*` nodes, none on the
new node. (`validate` exits 0 on failure, so the assertion is on the last **line**.)
