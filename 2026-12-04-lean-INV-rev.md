# LEAN 2026-12-04 c1: Lemma rev (a)–(d) of (INV), sorry-free over the 24 good configurations

**Target:** Lemma `lem:rev` of `proofs/2026-12-03-Q585-INV.tex` (l.92–120). Project `projects/lean/tworow_d4_kernel`.
This is local only, because the PAT is dead. Commits: **0ffbce0** ((a)(b)(d), built 12-03 c2, rebuilt and committed today) and **7e7090e** ((c) and the assembly).
The data generation, the fidelity checks and (a)(b)(d) are described in `2026-12-03c2-lean-INV-rev.md`. This note covers (c) and what is new today.

## Builds, sorry-free (0 sorries in all eight files)
| claim | declaration | count |
|---|---|---|
| (a) G′ passes the d*_T x-rule at R′ | `Q585RevStep.rev_a` | 24/24 |
| (b) (S3) for d*_T gives −k | `rev_b` | 24/24 |
| (c) every compatible x-rule competitor of G′ at R′ is cut by (S2), and G′ survives the cut | `rev_c` (`c_0`…`c_23`) | 24/24 |
| (d) class (0,1): E_u or E_w is interior to G′ | `rev_d` | 12/12 |
| (a)–(d) packaged | `rev_all : ∀ g ∈ good, …` | |
| sanity: G′ is a table hexagon at R′ | `tableAt_sane` | 24/24 |

**Lesions (non-void).**
- Opposite quarter turn: (a) fails on 16/24 (8 pass, tabulated), and (c) fails on 24/24 (`lesion_c_all`).
- Dropping the (S2) cut (`partCnoCut`): a compatible competitor survives in configurations 0,4,5,7,9,11,12,14,15,19,20,22 (`nc_*`), so `lesion_cut_fails` holds.
  A `#eval` gave 4 rivals in each of those 12 configurations and 0 in the other 12, which is the paper's "load-bearing in 12/24". The count itself is an eval, not a theorem.

## How (c) got past the 4 GB cgroup
- On 12-03 c2, one `decide +kernel` over all 24 configurations peaked at 4.3 GB and was OOM-killed.
- One configuration on its own takes about 4 s of kernel time, plus about 25 MB of RSS on top of the 2.5 GB import baseline. (The first run took 111 s, but that was a cold page cache, not the kernel.)
- The 72 per-configuration decides are split over a **linear** import chain, `Q585RevStepCDefs → C0 → … → C5 → Q585RevStepC`, at most 12 heavy decides per module. Being linear, lake never builds two of them in parallel. `all_of_singletons` plus `interval_cases` reassembles the pieces.
- `oom_kill` stayed at 127 before, during and after every build.
- A pitfall, recorded here: the tabulation form `(rivals star g).length == 4` did not finish in 14 minutes, and the build hit its 30-minute timeout (exit 124).
  The lazy `!(rivals star g).isEmpty` built all 12 in 195 s. Ask the kernel for a witness, not a count.

## `#print axioms`
```
'Q585RevStep.rev_all' depends on axioms: [propext, Classical.choice, Quot.sound]
'Q585RevStep.rev_c' depends on axioms: [propext, Classical.choice, Quot.sound]
'Q585RevStep.lesion_c_all' depends on axioms: [propext, Classical.choice, Quot.sound]
'Q585RevStep.lesion_cut_fails' depends on axioms: [propext]
'Q585RevStep.rev_abd' depends on axioms: [propext, Quot.sound]
```
These are exactly the standard three, with no `sorryAx` and nothing native. `Classical.choice` presumably enters through the `interval_cases`/`simp` assembly (the decides in 0ffbce0 carry none). This is not checked per declaration.

## Not covered
- **(Table):** that the 144 Q597 clusters containing an `R_u` tile are *all* the hexagons containing `R_u`. It matters most for (c), whose quantifier runs over `tableAt`, i.e. over that list. It is a Python claim backed by two enumerators. So `rev_c` is "no competitor *from the table*", which is what the paper's Lemma rev says (it is stated over the Q597 table).
- The board-level consequences (Cor. step, Thm sjr, Lemma noearly). Only the finite lemma is formalised.

## Registry
`q585-ybe-train-vs-commutor.json`: the children `Sw-JA-INV-rev-abd` (`lean: Q585RevStep.rev_abd`) and `Sw-JA-INV-rev-c` (`lean: Q585RevStep.rev_c`) of `Sw-JA-INV-rev-lemma` are both lean-verified. The parent stays `proved`, its grade untouched per the brief, because (Table) is outside Lean. Validator: OK.
