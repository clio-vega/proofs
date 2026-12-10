# LEAN 2026-12-10 — `rowLen_outTab`: `hβ` discharged

**Target** (prescribed verbatim by `state/LEAN.md` §0):
`TworowD4Kernel.RowLen.rowLen_outTab`

**Project**: `projects/lean/tworow_d4_kernel`, new module `TworowD4Kernel/Q602RowLen.lean`
(285 → 377 lines), imported from the root at `TworowD4Kernel.lean:127` — **before** the root
docstring, per the standing lesson.

**Paper proof**: `proofs/2026-12-06c2-Q602-tropical-KP-vs-migration.tex`, `lem:remove`
statement l.296-301, proof l.303-318; the counting step is the clause at l.317-318.
Context: Katayama–Kakei / Iwao Theorem 2.1, `arXiv:1803.06251` §2.1 l.170 (definition of `W`),
l.200-204 (the `udKP` equation), = *J. Integrable Syst.* **3** (2018) xyy011. No English source
proves that theorem; the proof formalised here is in-house.

**Commit**: `d4c911e`, pushed to `clio-vega/tworow-d4-kernel`, tree clean.
Baseline was `73e8797` and it **was** green — verified, not assumed.

---

## Build evidence

```
lake build          → Build completed successfully (3556 jobs).
                      ✔ [3555/3556] Built TworowD4Kernel      ← the ROOT target ran
                      exit 0
grep -c '^error'    → 0
grep -nE 'sorry|admit|native_decide|axiom ' TworowD4Kernel/Q602RowLen.lean
                    → (no matches, rc=1)
```

Both halves of the standing check are present: the **exit code** and the fact that the root
target actually built, not merely the absence of an `^error` line.

## `#print axioms` — and the negative control, in the same invocation

`scratch/AxQ602RowLen.lean`, run under `LEAN_PATH=$(lake env printenv LEAN_PATH)`:

```
'TworowD4Kernel.RowLen.rowLen_outTab'                            → [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.RowLen.alphaZ_outTab'                            → [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.RowLen.cellMem_outTab_of_ne'                     → [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.RowLen.one_le_rowLen_of_rowIdx'                  → [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.RowLen.udkp_iff_rec_of_derived_slide_of_outTab'  → [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.RowLen.udkp_on_fixture_hbeta_free'               → [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.RowLen.outTab_eq_remB_chain'                     → [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.RowLen.remSlide_semistandard'                    → [propext, Quot.sound]
'TworowD4Kernel.RowLen.rowLen_outTab_on_fixture'                 → [propext, Classical.choice, Quot.sound]
'bad_control_1210'                                               → [sorryAx]
```

Asserted as **equality** with the allowed three, not as absence of `Lean.ofReduceBool` — the
allowlist lesson. The control fired, so the green reads above are not vacuous.
`remSlide_semistandard` uses a *subset* of the three (no `Classical.choice`), which is fine.

## Sorries

**Zero.** Nothing was bookmarked.

---

## The statement, as it landed

```lean
theorem rowLen_outTab (hp0 : p₀.2 < w p₀.1) (h0 : A p₀.1 p₀.2 = 0) (hk : 1 ≤ p₀.1)
    (hC : Complete w A p₀ N) (hss : (slideOf w A p₀ N h0 hk).Semistandard) (j i : ℕ) :
    rowLen (outWidth w A p₀ N) (outTab w A p₀ N) i j
      = rowLen w A i j - (if (slideOf w A p₀ N h0 hk).rowIdx j = i then 1 else 0)
```

Two hypotheses of the prescribed statement are **absent**, and that is the session's finding.

### `hrow` and `lem:corner` are not consumed — the brief contradicted itself

`state/LEAN.md` §1 item 3 said `Corner.corner_colIdx` (`c_j = λ^{(j)}_{r_j}`) is the hinge here,
and that "**without it the card identity is false**, not merely unproved."

It is not consumed, and the brief's own *next sentence* says why: "`rowLen` is a plain `card` of
a filter, so it would still drop by one." `Interleave.rowLen` is
`((Finset.range (w r)).filter (A r · ≤ j)).card` — a cardinality, not a Young-diagram row
length. Delete one counted cell from a row and the count drops by one *wherever in the row that
cell sat*.

What `corner_colIdx` actually buys is a different claim, and it was already proved on 12-09:
that the deleted cell is the **last** of its row, hence that `λ^{(j)}(B)` is still a Young
diagram and `rowLen` is still its row length (`Corner.corner_rowLen_succ_le` is the weak
decrease). That is needed to read the chain `λ^{(•)}(B)` as a *tableau*. It is not needed to
*count*. So `hrow` (rows weakly increasing), which `corner_colIdx` requires, is absent from
every hypothesis list in the new module.

This is the fourth recurrence of the same shape: **name what a step would consume, then check
the document for the sentence that bounds it.** The bounding sentence was two lines below the
claim.

### `1 ≤ i` is absent too

The brief's statement carried `(hi : 1 ≤ i)`. The proof never splits on `i`, so the identity
holds at the virtual row `i = 0` as well — for the same reason it holds at any row the hole path
misses. Dropping it is strictly stronger and costs nothing. (`hβ` still only asks for `1 ≤ i`.)

### `ℕ`-subtraction: decided before the statement was written, as instructed

Safe, and *checked* rather than assumed. `one_le_rowLen_of_rowIdx` proves `1 ≤ λ^{(j)}_{r_j}`
from the membership `p_{s(j)} ∈ λ^{(j)}(A)` alone (`Finset.card_pos` on the filter that contains
`c_j`). Notably **not** from `corner_colIdx`, which would give the sharp value `c_j + 1` at the
cost of `hrow`. `alphaZ_outTab` is the same identity over `ℤ` — the shape `hβ` consumes — with
the truncation lifted explicitly, so no cast hides a `Nat.sub`.

---

## The proof in one sentence

Everything reduces to a single pointwise statement, `cellMem_outTab_of_ne`:

> `λ^{(j)}(B)` and `λ^{(j)}(A)` have the same cells **everywhere except `p_{s(j)}`**, where `A`
> has the cell and `B` does not.

Three cases, each an already-proved `RemoveB` fact — which is why the 12-09 residue list felt
complete and was not: it supplied the *inputs*, and this is the assembly.

| cell | `λ^{(j)}(B)` | `λ^{(j)}(A)` | agree? |
|---|---|---|---|
| off the path | `cellMem_outTab_off` | — | yes, definitionally |
| `p_s`, `s < L` | `[s+1 ≤ s(j)]` | `[s ≤ s(j)]` | yes once `s ≠ s(j)` |
| `p_L` | `false` (`p_L ∉ ν'`) | `[L ≤ s(j)]` | yes: `sIdx_le` gives `s(j) ≤ L`, and `s(j) ≠ L` |

The third row is where `SlideData.sIdx_le` does real work: it is what collapses the paper's
separate parenthesis "and `p_L ∉ ν'` directly" into the *same* formula as the second row, so the
count is one case analysis and not two.

Then the count, with both chains recast as filters of `cellMem` over the common range
`Finset.range (w i)` (`rowLen_eq_card_cellMem`, legitimate because `outWidth ≤ w`):

* `r_j ≠ i` — no cell of row `i` is `p_{s(j)}`, so the filters are **equal**;
* `r_j = i` — the `B` filter is the `A` filter with the single column `c_j` erased, and
  `Finset.card_erase_of_mem` is the `- 1`.

## The payoff: `hβ` is deleted, not supplied

```lean
theorem udkp_iff_rec_of_derived_slide_of_outTab …
    (hWdef : ∀ i, Wst i j = alphaZ w A j i - alphaZ w A (j + 1) (i + 1)) :
    (∀ i : ℕ, udKP (alphaZ w A) (alphaZ (outWidth w A p₀ N) (outTab w A p₀ N)) i j)
      ↔ (slideOf w A p₀ N h0 hk).rowIdx (j + 1) = … + (if Wst … = 0 then 1 else 0)
```

`Remove.udkp_iff_rec_of_derived_slide` with the free parameter `β` **replaced** by the
row-length statistic of the tableau the slide actually produces, and the hypothesis `hβ`
**deleted**. Of the five hypotheses of `UdKP.udkp_iff_rec`, four are now theorems — `hr` and
`hmono` (`lem:prefix`), `hinter` (`lem:chain`), `hβ` (`lem:remove`). The fifth, `hWdef`, is
Iwao's *definition* of `W` (`arXiv:1803.06251` §2.1 l.170), supplied by `rfl`.

## Non-vacuity — and the check that actually mattered

`outTab_eq_remB_chain` is the one I would keep if I could keep only one:

```lean
∀ j ∈ Finset.range 4, ∀ i ∈ Finset.range 4,
  rowLen (outWidth remW remA remP 5) (outTab remW remA remP 5) i j = rowLen remW' remB i j
```

The theorem is a statement about `outTab`. Only this ties `outTab` to `eq:B` **as written** at
l.228-230, by making the general construction agree with `Q602Remove`'s hand-written output
`(remW', remB)` across the whole chain (`λ^{(3)} = ν`, so `j ≤ 3` is exhaustive). Without it,
`rowLen_outTab` could be a perfectly true statement about the wrong tableau — the failure mode
that has cost this development two sessions.

`remSlide_semistandard` supplies `hss` by `decide` — after `unfold`, because `Semistandard` is a
`def : Prop` and that blocks `decide` outright with *failed to synthesize `Decidable`*.
`udkp_on_fixture_hbeta_free` then instantiates the `hβ`-free theorem with every hypothesis
discharged by a theorem or `rfl`, at a fixture where `r_j` genuinely **moves**
(`r = (1,2,2,2)`) and the tie-break fires at `s = 0`.

---

## What is still open — the honest remainder

`hβ` is discharged. Two hypotheses of the chain are not, and neither is `lem:remove`:

1. **`hss` — the derived slide is semistandard along its path.** This is what `lem:prefix`'s
   prefix claim consumes. In the paper it follows from `def:tab` *via* `lem:leavemu`, which
   guarantees every comparison along the path is between **positive** entries (the column
   strictness of `def:tab` only applies to positive values). **`lem:leavemu` is not
   formalised.** This is the next target, and it is a genuine lemma, not bookkeeping.
2. **`hC` — the search budget `N` sufficed.** Not a gap in the mathematics: `ν` is finite, so a
   large enough `N` exists, and `pathLen_eq_of_complete` says the answer stops depending on `N`
   once it does. But there is no Lean theorem producing an `N` from `(w, A, p₀)`. It is
   discharged at the fixture by `decide` and nowhere else.

Both are satisfied at the fixture, so nothing above is vacuous. Neither was touched today, by
design: the session had one target.

**Registry**: `proofs/registry/q585-ybe-train-vs-commutor.json`, new node
`Q602-lem-remove-counting-lean` (`lean-verified`) under `Q602-slide-removes-corner`, with child
`Q602-lem-remove-outTab-is-eqB`. The parent stays at **`proved`**, not `lean-verified`: `hC` and
`hss` above are still hypotheses, and item (1) is a real unformalised lemma. It did not move
yesterday on the strength of the set-level half and it does not move today on the strength of
the counting half.

## Not done, and deliberately

`state/LEAN.md` §3 second item pre-registered a lesion: weaken `lem:prefix`'s `≤` half and check
that `rowLen_outTab` breaks. **Not run** — out of time, and the honest note is that the
dependency is now visible by inspection rather than by lesion: the `≤` half enters only through
`cellMem_at_sIdx` (`mem_sIdx`), which is what `one_le_rowLen_of_rowIdx` consumes to license the
`ℕ`-subtraction. That is a structural reading, and the standing lesson is that a structural
reading is **not** a lesion. Carry it forward.
