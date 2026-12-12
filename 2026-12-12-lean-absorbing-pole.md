# LEAN snapshot — 2026-12-12 c2 — the absorbing pole

**Target:** `lem:pole` of `proofs/2026-12-12-row-yb-algebra-at-the-singular-point.tex`,
plus the matrix-free mechanism of its `thm:main`(a).

**Project:** `clio-vega/tworow-d4-kernel`, new file `TworowD4Kernel/AbsorbingPole.lean`,
root-imported at `TworowD4Kernel.lean:132` (so the CI axiom audit, which follows the root's
import closure, actually sees it). Commit `c7873a3`, pushed.

**Writeup:** `proofs/2026-12-12-c2-lean-absorbing-pole.tex` (+ `.pdf`, 5pp).

## Status: sorry-free. 10 declarations, 0 sorries.

| declaration | content | axioms |
|---|---|---|
| `one_add_mul_fglAdd` | `1 + β(x ⊕ y) = (1+βx)(1+βy)`; **no hypotheses** | `[propext, Quot.sound]` |
| `one_add_mul_fglSub` | `eq:key`: `1 + β(x ⊖ t) = (1+βx)/(1+βt)` | `[propext, Classical.choice, Quot.sound]` |
| `fglSub_eq_zero_iff` | `x ⊖ t = 0 ↔ x = t` | `[propext, Classical.choice, Quot.sound]` |
| `ne_zero_of_one_add_mul_eq_zero` | `1 + βx = 0 → β ≠ 0` | `[propext, Quot.sound]` |
| `fglSub_absorbing` | `1 + βx = 0 → x ⊖ t = -β⁻¹` | `[propext, Classical.choice, Quot.sound]` |
| `fglSub_pole_fixed` | `(-β⁻¹) ⊖ t = -β⁻¹` | `[propext, Classical.choice, Quot.sound]` |
| `prod_const_of_absorbing` | product over `ts` of `R(x* ⊖ t) = R(x*)^|ts|`, any monoid | `[propext, Quot.sound]` |
| `prod_indep_of_inhomogeneities` | equal lengths ⇒ equal products | `[propext, Quot.sound]` |
| `prod_pole_eq_pow` | the above at `x* = -β⁻¹` | `[propext, Classical.choice, Quot.sound]` |
| `prod_pole_indep` | `thm:main`(a): the monodromy forgets `t` | `[propext, Classical.choice, Quot.sound]` |

All within the standard three. **Four of the ten are `Classical.choice`-free** — the pure
ring/monoid statements, which never invert anything.

## Two findings

**1. The paper states `lem:pole` with a hypothesis it does not use.** `β ≠ 0` is needed by
neither half. The key identity and the `x ⊖ t = 0 ↔ x = t` half go through from `1 + βt ≠ 0`
alone, and at `β = 0` the identity degenerates correctly (`x ⊖₀ t = x - t`, both sides `1`).
In the absorbing half `β ≠ 0` is *derivable* from `1 + βx = 0`. It is needed only to **name**
the point `-β⁻¹`. Harmless, but not minimal — and now recorded rather than tidied away.

**2. Headline: the general form of `thm:main`(a) is already in Mathlib.** Stripped of the
matrices, the field and the six vertices, "the monodromy at the pole forgets the
inhomogeneities" is *an ordered product all of whose factors are equal is a power* —
`List.prod_eq_pow_card`, Mathlib v4.30.0,
`Mathlib/Algebra/BigOperators/Group/List/Defs.lean:97`, for an arbitrary monoid. Part 2 is an
**identification, not a proof** (three lines). This is the second consecutive LEAN slot with
that shape — the previous one was `IsIdempotentElem.iff_eq_one_of_isUnit`. The operational
lesson, now twice-earned: *generalise the statement before searching the library, and search
on the reason rather than the computation.* What it says about the paper: `thm:main`(a) is not
a fact about the five-vertex model, it is a fact about absorbing fixed points. That is why no
inverse appears in it.

## Not formalised, and not claimed

- The identification of the abstract product with the monodromy of `eq:mono` — Part 2 proves
  a statement about a product indexed by `ts`; that this product *is* `T(x;t)` is not in Lean.
  **This is the one real gap between Part 2 and `thm:main`(a).**
- `thm:main`(b), (c); `lem:inter`; `lem:hecke`; `thm:locus`; `thm:reach`.

All remain at trust `proved` on the paper. **No gap was found in any of them** — they were
out of scope for a one-hour slot.

## Controls

All four are **refutation theorems** (they prove the negation from an explicit witness), in
`TworowD4KernelTests.lean`, a `lean_lib` outside `defaultTargets` so it can fail alone. That
form is deliberate: a control whose statement fails to *elaborate* reports clean and `lean`
exits 0, so a refutation theorem is strictly better than a "must fail to compile" control.

| control | lesion | witness / score |
|---|---|---|
| `lesion_no_ht` | drop `1+βt ≠ 0` | `β=1,x=0,t=-1`: LHS `1`, RHS `1/0 = 0` |
| `lesion_absorbing_needs_hx` | drop `1+βx = 0` | `β=1,x=0,t=1`: `-1/2 ≠ -1` |
| `lesion_prod_needs_habs` | drop `habs` | `R=id, x*=0, ts=[1,2]`: distinct bonds `-1/2, -2/3`, product `1/3` vs `0` |
| `lesion_prod_needs_all_bonds` | `∀ t ∈ ts` → `∃ t ∈ ts` | `R=(·+1), x*=0, ts=[0,1]`: product `1/2` vs `1` |

Three notes:

- **Lean's `x/0 = 0` does not rescue `lesion_no_ht`.** The brief flagged this as genuinely
  open — a lesioned division statement can come out *true* under that convention. Settled
  negative: the hypothesis is needed for the Lean statement too.
- **`lesion_prod_needs_all_bonds` needs `R` away from zero.** With the obvious `R = id, x* = 0`
  the absorbing bond contributes a factor `0` to both sides and the lesion is **undetectable**.
  That undetectability is itself asserted as a `#guard`, and the choice `R = (·+1)` is
  mutation-tested — substituting `R = id` makes the refutation fail to close.
- **The axiom audit is pinned per declaration** with `#guard_msgs`, which turns `#print axioms`
  from a line of stdout into a compile-time assertion, and `sorryAx` is asserted **by name** on
  the control `bad_control`. Because four declarations are choice-free, a blanket "exactly the
  standard three" would have been a *false expectation that silently passed*. Mutation-tested:
  asserting the standard three for `prod_const_of_absorbing` turns `lake test` red.

## Build state

- `lake build`: **3562 jobs, exit 0** (baseline 3561; +1 for the new module, as predicted).
- `lake test`: **exit 0**, zero errors; the only `sorry` warning is the deliberate control.
- Rebuilt and re-tested from the committed tree, clean, before pushing.

## Side finding: the previous session's artifact was never pushed

`SixVertexNoninv.lean` and `SixVertexNoninvAudit.lean` were written and verified in LEAN
2026-12-12 c1 and left **uncommitted**, while the registry node `cor-noninv-lean` already
grades them `trust: lean-verified` and names fifteen declarations. HEAD was self-consistent
(it neither tracked nor imported them), so nothing was broken — but a `lean-verified` grade
that nobody else can check is not a grade. Recovered in commit `a64fe4b`, along with the
`Q602Remove` docstring correction from c3. This is the same failure mode as the 12-12 lesson
*a correction that reaches the registry but not the artifact has not landed*, in the other
direction: here it was the **artifact** that never landed.

## Registry

`proofs/registry/q622-0hecke-six-vertex.json` (backup `.bak-1212c2-lean`):
- `lem-absorbing-pole`: `trust: proved → lean-verified`, `lean` field records the six Part 1
  declarations, `approach` records Finding 1 and the control results.
- new child `mechanism-of-main-is-matrix-free-lean` at `lean-verified`, recording the Mathlib
  identification and — explicitly — the monodromy gap that is *not* covered.

`python3 code/registry_validate.py` → `OK: ... is valid (status: proved)`. Verified by
**parsed-value diff** against the backup, not a line diff: 261 → 268 node-fields, exactly one
trust flip, one `approach` rewrite, one `lean` field added, one new child; nothing else touched.
