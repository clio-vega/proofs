# LEAN snapshot — 2026-12-06 c2 — LR2's conjugate-index forcing step

**Target.** `\lem{LR2}` case `y_{p-1} < w_{q-1}` of
`proofs/2026-12-06-Q585-betaQ-switching.tex` (statement l.189, the relevant proof
paragraph l.204–210), with `\lem{conf}` (l.156) supplying its route bound as a
hypothesis. Index/conjugate skeleton only.

**Project.** `lean/tworow_d4_kernel`, new module
`TworowD4Kernel/Q585LR2Index.lean`, namespace `TworowD4Kernel.LR2`.
Commit `2a1e75e`. Imported from the root `TworowD4Kernel.lean` (so the CI
axiom-audit import closure reaches it); full `lake build` green, 3549 jobs.

**Headline declarations.**

```lean
theorem colLen_pred_eq_of_rowLen_lt {α : YoungDiagram} {p q : ℕ}
    (hrow : α.rowLen p = q) (hlt : α.rowLen (p + 1) < q) :
    α.colLen (q - 1) = p + 1

theorem lr2_route_row_eq {α : YoungDiagram} {p q r : ℕ}
    (hrow : α.rowLen p = q) (hconf : p ≤ r) (hr : r < α.colLen (q - 1))
    (hlt : α.rowLen (p + 1) < q) : r = p

theorem lr2_alpha_succ {α : YoungDiagram} {p q r : ℕ}
    (hrow : α.rowLen p = q) (hconf : p ≤ r) (hr : r < α.colLen (q - 1))
    (hne : r ≠ p) : α.rowLen (p + 1) = q
```

`α'_j` is `α.colLen j`; the bridge is Mathlib's
`YoungDiagram.mem_iff_lt_colLen : (i,j) ∈ α ↔ i < α.colLen j`. Partitions are not
re-encoded as sorted lists, and the antitonicity of `rowLen`/`colLen` comes free from
`YoungDiagram.isLowerSet`.

## Sorry-free: everything. 31 declarations (29 theorems + 2 diagram `def`s), 0 sorries.

`grep -c sorry` on the module returns 0. `#print axioms` on all 29 theorems returns
exactly

```
[propext, Classical.choice, Quot.sound]
```

— checked declaration by declaration, not just for the headline. No `native_decide`, no
`decide`, no `#guard` (see "Why no `#guard`" below).

## Scope — what is hypothesis, not theorem

Everything about *entries*. The tableau content of LR2 —

* "column insertion only lowers entries along its route",
* "`y_{p-1}` is `≥` every entry of row `p` of `T`",
* the identification `w_{q−1} = T(p, q−1)`, and so
* the step from `r_{q-1} = p` to the contradiction with `y_{p-1} < w_{q-1}`

— is assumed. It enters the formal statements only through `hne : r ≠ p`, which is that
argument's *conclusion*. So the green build is evidence about the index arithmetic of
LR2 case 2 and nothing else; in particular it is not evidence about the insertion
lemmas, and not about the parent `betaQ-equals-switch-of-betaCM`.

That parent is untouched (and is at `proved`, not `computed` as the brief said — REVIEW
owns its grade this cycle). The new node is the child `LR2-conjugate-index-step` of
`LR2-equal-boxes-adjacent`, at `lean-verified`, with the scope caveat written into its
`approach`. `python3 code/registry_validate.py` on
`proofs/registry/q585-ybe-train-vs-commutor.json` returns, as its **last line**,
`OK: ... is valid`. Backup at `.bak-1206c2-lean-pre`.

## Two findings on the paper proof — neither is a gap

**1. The side condition `q ≥ 1` is redundant, in both statements.** The brief asked for
a `q = 0` counterexample to the statement with `hq` dropped. There is none, and the
reason is worth recording:

* in the forcing step, `α.rowLen (p+1) < q` is *unsatisfiable* at `q = 0`, so `hq`
  follows from `hlt`;
* in the packaged form, `q = 0` gives `α.rowLen (p+1) ≤ α.rowLen p = 0` by antitonicity
  — which is the paper's own parenthetical at l.207, so the paper already knew this and
  the hypothesis simply never needed stating.

Recorded as the two proved hypothesis-free statements `hq_is_redundant_route` and
`hq_is_redundant_succ`, which *are* the briefed statements with `hq` deleted. Both the
briefed forms are also in the file; neither carries `hq`, so the file proves something
very slightly stronger than asked.

**2. The forcing step consumes an inequality where the paper proves an equality.** The
paper's chain is `(p+1,q−1) ∉ α` **and** `(p,q−1) ∈ α`, hence `α'_{q−1} = p+1`, hence
`r_{q−1} ≤ p`. Only the *upper* bound `α'_{q−1} ≤ p+1` is ever used, and that half needs
just `(p+1,q−1) ∉ α`, i.e. only `hlt`. So `hrow : α_p = q` — which is exactly what
supplies `(p,q−1) ∈ α` and therefore the *lower* bound — is **not load-bearing in the
forcing step**:

```lean
theorem colLen_pred_le_of_rowLen_lt (hlt : α.rowLen (p + 1) < q) :
    α.colLen (q - 1) ≤ p + 1
theorem lr2_route_row_eq_sharp (hconf : p ≤ r) (hr : r < α.colLen (q - 1))
    (hlt : α.rowLen (p + 1) < q) : r = p      -- no hq, no hrow
```

`hrow` *is* load-bearing in the packaged form, where the conclusion names `q`
(`lesion_drop_hrow_succ`). The paper's equality is correct and is formalised too; this
is a sharpening, not a correction.

## Lesions — all kernel-checked

Each is a refutation of the ∀-statement with one hypothesis deleted, with an explicit
diagram. **Load-bearing:**

| hypothesis | statement | witness |
|---|---|---|
| `hconf` (`\lem{conf}`'s `r_{q-1} ≥ p`) | forcing step | `α=(2,2)`, `p=1`, `q=2`, `r=0` |
| `hconf` | packaged form | same |
| `hlt` (case assumption `α_{p+1} < q`) | forcing step | `α=(2,2,2)`, `p=0`, `q=2`, `r=1` |
| `hlt` | conjugate computation | `α=(2,2,2)`, `p=0`, `q=2` |
| `hne` (all the tableau content) | packaged form | `α=(2,2)`, `p=1`, `q=2`, `r=1` |
| `hrow` (`α_p = q`) | packaged form | `α=(2,2)`, `p=0`, `q=1`, `r=1` |

**Redundant, no counterexample exists:** `hq`. Reported as finding 1 above rather than
as a lesion.

**Non-vacuity** (`a-lesion-can-be-void-on-the-lattice`: the lesions mean nothing if the
un-lesioned hypothesis sets are empty). Both are satisfiable:
`route_hyps_satisfiable` at `α=(2,2)`, `p=1`, `q=2`, `r=1`; `succ_hyps_satisfiable` at
`α=(2,2,2)`, `p=0`, `q=2`, `r=1`, where the conclusion `α_{p+1} = q` is true and
non-trivial. Note the forcing step's conclusion really is *forced* and not read off
`hr`: at the first witness `hr` alone leaves `r ∈ {0,1}`, and `hconf` is what picks `p`.

## Why no `#guard`, and one new mechanical fact

`YoungDiagram.rowLen` and `colLen` are defined by `Nat.find`, which is **not
kernel-reducible** — the same shape as `finset-sort-is-not-kernel-reducible`. So
`decide` and `#guard` are unavailable for *any* statement about row or column lengths,
and every witness above is a proof term rather than an evaluation. Nothing was added to
`TworowD4KernelTests.lean` for that reason.

Three small gaps in the Mathlib API, filled locally:

* `rowLen_ofRowLens'` — `rowLen_ofRowLens` with the index a bare `ℕ` plus a bound
  (Mathlib's takes `Fin w.length`);
* `rowLen_ofRowLens_of_length_le` — rows past the end of the list are empty (Mathlib has
  `rowLens_length_ofRowLens` but not this);
* `colLen_eq_of` / `colLen_eq_of_rowLen` — pin a column length from one membership and
  one non-membership, resp. from two row lengths. For a lower set that is all it takes,
  and it is how every concrete `α'_j` above is computed.

Also: `Mathlib.Combinatorics.Young.YoungDiagram` does **not** transitively import
`norm_num`. `omega`, `simp` and `decide` are available; `norm_num` is not, and reports
as `unknown tactic` — which at a glance reads as a malformed proof term rather than a
missing import.
