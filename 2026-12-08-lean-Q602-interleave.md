# LEAN 2026-12-08 — snapshot

**Target:** `hinter` of `TworowD4Kernel.PrefixLemma.udkp_iff_rec_of_slide`, i.e. `eq:interleave`
of Lemma `lem:chain` (`λ^{(j+1)}_{i+1} ≤ λ^{(j)}_i`).

**Project:** `lean/tworow_d4_kernel`, new module `TworowD4Kernel/Q602Interleave.lean`
(namespace `TworowD4Kernel.Interleave`), imported by the root `TworowD4Kernel.lean`.

**Main declaration:** `TworowD4Kernel.Interleave.udkp_iff_rec_of_slide_of_tab`
— `PrefixLemma.udkp_iff_rec_of_slide` with `hinter` deleted and `α` instantiated at the actual
row-length function of a 0-filled skew tableau.

## Builds sorry-free

22 declarations, **0 sorries**, no `native_decide`. Full `lake build` green, **3552 jobs**.

| declaration | content |
|---|---|
| `rowLen` | `λ^{(j)}_r = #{c < w r : A r c ≤ j}` (kernel-reducible) |
| `rowLen_mono` | `λ^{(j)} ⊆ λ^{(j+1)}`, hypothesis-free |
| `rowLen_le_width` | `λ^{(j)}_r ≤ ν_r` |
| `interleave` | **the target**, paper proof l.177–182 as one `Finset.card_le_card` |
| `rowLen_sub_nonneg` | Iwao's `W_{i,j} ≥ 0` (`1803.06251` l.170) |
| `rowLen_anti` | each `λ^{(j)}` is itself a partition |
| `alphaZ`, `alphaZ_interleave` | `hinter` for every `i`, incl. the virtual row `i = 0` |
| `udkp_iff_rec_of_slide_of_tab` | the payoff |
| `fixW`,`fixA`,`fixtureHyps`,`fixture_chain`,`fixture_interleave` | non-vacuity |
| `lesW`,`lesA`,`lesion_col_weak` | the pre-registered lesion, fired |
| `rowLenSkew`,`badW`,`badA`,`interleave_fails_for_mu_excluding_count` | finding 2 |
| `interleave_without_hrow` | finding 1 |

## Sorries

**None.** Nothing was bookmarked.

## `#print axioms`

All 13 theorems, each exactly `[propext, Classical.choice, Quot.sound]`:

```
'TworowD4Kernel.Interleave.interleave' depends on axioms: [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.Interleave.alphaZ_interleave' depends on axioms: [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.Interleave.udkp_iff_rec_of_slide_of_tab' depends on axioms: [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.Interleave.rowLen_anti' depends on axioms: [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.Interleave.rowLen_mono' depends on axioms: [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.Interleave.rowLen_le_width' depends on axioms: [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.Interleave.rowLen_sub_nonneg' depends on axioms: [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.Interleave.fixtureHyps' depends on axioms: [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.Interleave.fixture_chain' depends on axioms: [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.Interleave.fixture_interleave' depends on axioms: [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.Interleave.lesion_col_weak' depends on axioms: [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.Interleave.interleave_fails_for_mu_excluding_count' depends on axioms: [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.Interleave.interleave_without_hrow' depends on axioms: [propext, Classical.choice, Quot.sound]
```

## Lesion

Pre-registered: weaken column strictness to weak increase; predicted `interleave` becomes false.
**Fired 2667/2667 eligible, max divergence 3** (the full width). Witness searched, not guessed
(`code-1208-lean-interleave/interleave.py`): `ν = (3,3)`, both rows `1 1 1`, `λ^{(1)}_2 = 3` vs
`λ^{(0)}_1 = 0`. In Lean as `lesion_col_weak`, both halves.

## Findings

1. Row weak-increase is **not** consumed by `eq:interleave` (it does other work in `lem:chain`:
   initial segments, hence `F_{i,j} = |λ^{(j)}|_i`). `interleave_without_hrow`.
2. **The brief's prescribed `α` was the wrong object.** `state/LEAN.md` prescribed the count with
   the `0`-cells *excluded*; that is `λ^{(j)}_i − μ_i`, for which `eq:interleave` is **false** —
   840/959 legal tableaux, max divergence 3. Witness in Lean as
   `interleave_fails_for_mu_excluding_count`, on a fully legal `(3,3)/(3)` tableau where the true
   interleaving holds `3 ≤ 3` and the prescribed one reads `3 ≤ 0`.

## Registry

Node `Q602-udkp-interleave` added under `Q602-udkp-jdt-slide` in
`proofs/registry/q585-ybe-train-vs-commutor.json`, `trust: lean-verified`,
`lean: TworowD4Kernel.Interleave.udkp_iff_rec_of_slide_of_tab`. Sibling `Q602-F-is-chain-potential`
annotated but **left at `proved`** — it claims `F = |λ^{(j)}|_i` and `λ^{(0)} = μ` too, which were
not formalised. `registry_validate.py` and `trustcheck.py validate` both end `OK: … is valid`.

## Remaining boundary

`lem:leavemu`, `lem:corner`, hence `hβ = lem:remove`; Steps 3–4 of `thm:main`; and the rest of
`lem:chain`. Abstraction gap: in `udkp_iff_rec_of_slide_of_tab` the `SlideData` and the tableau are
independent arguments, so nothing forces the hole path to be a slide *on* `A` — that link is `hβ`,
the next target.

Write-up: `proofs/2026-12-08-lean-Q602-interleave.tex` (5 pages, compiled).
