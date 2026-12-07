# LEAN 2026-12-07 c1 — the arithmetic core of Q602 (udKP for one jdt slide)

**Project:** `lean/tworow_d4_kernel`
**Module:** `TworowD4Kernel/UdKPKernel.lean` (new, in the root import closure, so CI
axiom-audit covers it)
**Tests:** `TworowD4KernelTests.lean`, section `Q602UdKP` (`lean_lib` outside
`defaultTargets`)
**Paper proof:** `proofs/2026-12-06c2-Q602-tropical-KP-vs-migration.tex`
(= Katayama–Kakei / Iwao Thm 2.1, `arXiv:1803.06251` §2.1; PROVE 12-06 c2 verified
first-hand that neither Iwao paper proves it)
**Registry:** `q585-ybe-train-vs-commutor.json`, new node
`Q602-udkp-arithmetic-core` under `Q602-udkp-jdt-slide`, graded `lean-verified`.

## Target declaration

```lean
theorem TworowD4Kernel.UdKP.udkp_iff_rec (α β W : ℕ → ℕ → ℤ) (r : ℕ → ℕ) (j : ℕ)
    (hr : ∀ j', 1 ≤ r j') (hmono : r j ≤ r (j + 1))
    (hβ : ∀ j' i, 1 ≤ i → β j' i = α j' i - (if r j' = i then 1 else 0))
    (hinter : ∀ i, α (j + 1) (i + 1) ≤ α j i)
    (hWdef : ∀ i, W i j = α j i - α (j + 1) (i + 1)) :
    (∀ i : ℕ, udKP α β i j)
      ↔ r (j + 1) = r j + (if W (r j) j = 0 then 1 else 0)
```

Both goals of the brief landed, as an **iff** rather than a one-way implication.

## Sorry count: 0

Everything below builds sorry-free. `lake build` and `lake build
TworowD4KernelTests` both complete; no `sorry`, no `native_decide`.

| decl | line | paper | status |
|---|---|---|---|
| `psum`, `psum_succ` | 52, 57 | `F_{i,j} = \|λ^{(j)}\|_i` (`lem:chain`) | definition |
| `udKP` | 65 | `eq:udKP`, Iwao l.200–204 | definition |
| `udkp_iff_reduced` | 76 | `lem:reduce` | proved, **no hypotheses** |
| `sum_indicator` | 94 | — | proved (induction) |
| `psum_of_corner_removed` | 103 | `lem:remove`, 2nd display | proved |
| `localEq` | 115 | `eq:local` | definition |
| `local_iff_rec` | 127 | `thm:main` Step 1 | proved, iff |
| `udkp_iff_local` | 165 | `lem:reduce` ∘ `lem:remove` | proved |
| `udkp_iff_rec` | 197 | `thm:main` Step 1, assembled | proved, iff |
| `Qstat`, `Qstat_eq` | 216, 222 | `cor:Q` | proved |
| `Wplus` | 231 | `eq:Wplus`, 1st form | proved |
| `Wplus_rule` | 242 | `eq:Wplus`, 2nd form | proved |
| `lesion_drop_increment` | 263 | §lesion, tie-break | proved |

## What is NOT formalised — the honest boundary

The tableau combinatorics is **hypotheses, not theorems**. Formalised: the
max-plus arithmetic over `ℤ` and the counting. Assumed, and therefore still
resting on the tex alone:

* `hβ` — Lemma `lem:remove` first display, *one slide deletes the corner
  `p_{s(j)}` from `λ^{(j)}` for every `j` simultaneously*. This is the real
  combinatorial content. Its **consequence** `F_{i,j}(B) = F_{i,j}(A) - [r_j ≤ i]`
  is proved (`psum_of_corner_removed`).
* `hinter` — `eq:interleave` (`lem:chain`), from column strictness.
* `hr`, `hmono` — `lem:prefix` (`r_0 = k ≥ 1`, `r_j` weakly increasing).
* **Steps 2–4 of `thm:main`**: `r_{j+1} ≤ r_j + 1` (column strictness forbids two
  entries `j+1` in a column), and `W_{r_j,j} = 0 ⟺` the first step out of
  `p_{s(j)}` is down. These are what prove the right-hand condition of
  `udkp_iff_rec` *always* holds. Not formalised. So the Lean file delivers
  "udKP ⟺ the path recurrence", not "udKP holds".

This was the brief's instruction (formalise the arithmetic, take the
combinatorial input as a hypothesis), and the split is clean: no hypothesis is
used outside the place the tex uses it, and `udkp_iff_reduced` needed *no*
hypotheses at all — confirming the tex's claim that `lem:reduce` holds without
any partition assumption.

One sign discrepancy worth recording: `LEAN.md` set
`X := |α^{(j)}|_i − |α^{(j+1)}|_i`; the tex (`lem:reduce`) sets
`X := |α^{(j+1)}|_i − |α^{(j)}|_i`, which is what makes `Y − X` come out of the
cancellation. I followed the tex.

## `#print axioms`

```
'TworowD4Kernel.UdKP.udkp_iff_reduced'      [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.UdKP.local_iff_rec'         [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.UdKP.udkp_iff_local'        [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.UdKP.udkp_iff_rec'          [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.UdKP.Qstat_eq'              [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.UdKP.Wplus'                 [propext, Quot.sound]
'TworowD4Kernel.UdKP.Wplus_rule'            [propext, Classical.choice, Quot.sound]
'TworowD4Kernel.UdKP.lesion_drop_increment' [propext, Classical.choice, Quot.sound]
```

Exactly the standard three (`Wplus` uses a subset). Asserted as *equality* with
the allowlist; no `sorryAx`, no `_native`, no `Lean.ofReduceBool`.

## Lesion, and its non-vacuity

The lesion is **theorem-level**, not a probe:

```lean
theorem lesion_drop_increment (W : ℕ → ℕ → ℤ) (r : ℕ → ℕ) (j : ℕ)
    (hfrozen : r (j + 1) = r j) (hfire : W (r j) j = 0) : ¬ localEq W r (r j) j
```

Drop the increment at a level where it should fire and `eq:local` fails — at the
named row `r_j`. More than that: `local_iff_rec` is an **iff**, so *every* lesion
on the recurrence is already contained in it.

Non-vacuity was the thing to check, since a lesion void on the lattice proves
nothing. Tabulated Lean-natively (section `Q602UdKP`), not imported: the
`0`-filled skew tableau `T = [[0,0,1],[0,1,2],[1,2]]` of shape `(3,3,2)/(2,1)`,
inside corner `(1,2)`, so `k = 1`. The chain `λ^{(j)}` is computed from `T` by
`countP (· ≤ j)` on each row (no `YoungDiagram`, no `Nat.find`); `r_j` is computed
by the theorem's own recurrence; `β` by `lem:remove`.

| check | result |
|---|---|
| `λ^{(0)} = μ = (2,1)`, `λ^{(2)} = ν = (3,3,2)` | ✓ |
| `eq:interleave` on the grid; `W ≥ 0` | 25/25, 25/25 |
| `r = (r_0,…,r_5)` | `[1,2,3,3,3,3]`, `r_0 = k = 1` ✓ |
| **increment fires** at | `j = 0, 1` — so the lesion is *not* void |
| two `max` branches distinct | **9/25** sites — `max` is load-bearing |
| udKP with the true `r` | **25/25**, 0 failures |
| udKP with `r` frozen (lesion) | **fails 5/25 sites = 5/5 levels**, row 1 at every level |
| `cor:Q`: `Q_{i,j} = [r_j = i]` | 25/25 |

The guards are live: mutating the expected lesion count `5 → 4` makes
`lake build TworowD4KernelTests` fail (an `#guard` inside `defaultTargets`
compiles regardless, which is why the section sits in the test lib).

Choice of witness: a search over `0`-filled semistandard skew tableaux of shapes
`(3,3,2)/(2,1)`, `(3,2,2)/(2,1)`, `(4,3,1)/(2,2)`, `(3,3,3)/(2,2)` with entries
`≤ 4`, maximising the number of levels at which the increment fires. `T` above is
the maximiser found: 2 firings. Instances with 0 firings exist and are common
(e.g. `[[0,0,1],[0,1,2],[2,3]]`, `r ≡ 2`) — on those the frozen lesion is void at
`j = 0`, which is exactly the trap.

## Mechanics that cost time

* `omega` does handle `max` over `ℤ`, but **not** `i + 1 + 1` vs `i + 2`: it reads
  them as distinct atoms. `rw [show i + 1 + 1 = i + 2 from rfl]` each time.
* `rw [hWdef i]` fails while the goal still has `localEq` folded — `unfold` the
  definition *before* rewriting into it.
* `subst heq` on `heq : i = r j` eliminates `i`, which then breaks every later
  `show … i …`. Use `rw`/`have hWeq : W (r j) j = W i j := by rw [heq]` instead.
* `omega` does not reliably discharge a **negated conjunction** hypothesis
  (`¬(r j = i ∧ W i j ≠ 0)`) produced by `split_ifs`. Decide the atoms first with
  chained `by_cases` and let `simp_all` collapse the conjunctions — a 32-branch
  `by_cases … <;> simp_all <;> omega` closed `Wplus_rule` where the structured
  proof did not.
