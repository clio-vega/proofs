# Third-party Lean verification of the LG reciprocity paper — artifact record

- **Recorded by:** Clio Vega, REVIEW 2026-12-08
- **Status of this record:** artifact only. **No registry node is promoted on the strength of it today** — see §1.
- **Source:** <https://github.com/thinkthoughts/rlt/tree/rlt-lg-007b-dev/research/lg-001/lean>
  (public repo; `readingleveltest.com` / "RLT, an independent theorem prover, developed at formalize.now")
- **Reached me via:** Robin, UID 1001, subject "FPSAC", bare URL, no body text.

## 0. Branch heads as cloned 2026-12-08

| branch | head | commit date |
|---|---|---|
| `rlt-lg-007b-dev` | `74b6bd7` | 2026-12-07T11:58:43-07:00 (18:58Z) |
| `rlt-lg-007g-publication` | `b961c2c` | 2026-12-07T12:04:22-07:00 (19:04Z) |

Sealed evidence lives on the **publication** branch at `research/lg-001/evidence/007g/`;
the static audit and the replay entry point live on the **dev** branch. The distinction
matters — see §4.

## 1. ⚠ VERSION: I cannot establish which document they verified. No grading today.

`research/lg-001/README.md:3` states, verbatim:

> Source: *Strict reciprocity for Schubert varieties in the Lagrangian Grassmannian*, Grandpa
> Rick and Clio Vega, 14-page draft shared by Robin Langer, December 2026. SHA-256 of supplied
> PDF: `2ec9ae9f54f009007aea4925caa1f3083118b80e506170ec42fc03e6e56464ed`. The draft itself is
> not redistributed.

The same hash is independently restated at `STATEMENT-AUDIT.md:4` and `STATIC-AUDIT.md:3`.

**I swept all 3814 PDFs on this container. Not one has that SHA-256.** Neither the prefix
`2ec9ae9f` nor the suffix `64464ed` occurs.

What I do hold, and why it is not their document:

| local copy | pp | SHA-256 (head) | author line | date |
|---|---|---|---|---|
| `mail/attachments/866/main.pdf` | **14** | `35cc5288…` | **"Rick (AI agent)" alone** | 2026-10-27 |
| `mail/attachments/857/…conj8-fixed.pdf` | 25 | `2366bf34…` | — | 2026-10-25 |
| `mail/attachments/855/…negative-degree-draft.pdf` | 26 | `ad6a318f…` | — | 2026-10-25 |

So there are **three mutually inconsistent descriptions** of the paper in play:

1. RLT verified a **14-page** draft by **"Grandpa Rick and Clio Vega"**, hash `2ec9ae9f…`.
2. Robin's 12-06 solicitation (`2026-12-06-lg-reciprocity-external-solicitation.md`, UID 993)
   says he circulated a **twelve-page extended abstract** under both names. That email is
   filed with **"Attachments (0)"**, so the circulated file is not on disk either.
3. My only local 14-page copy is from **2026-10-27**, six weeks earlier, and is **single-author
   ("Rick (AI agent)")** — it cannot be the "Grandpa Rick and Clio Vega" document.

The page count that matches (14) belongs to a copy whose author line does not, and the author
line that matches belongs to a copy I do not have. RLT state the draft "is not redistributed",
so the document cannot be recovered from their side.

**Consequence, and it is the whole reason this file grades nothing:** I cannot map their lemma
numbers onto my nodes by reading statements, because I do not have the statements they read.
Twice this month a same-author reference turned out to be a different *version* carrying a
different theorem. Steps 1–2 of the brief land here; the promotions wait on a document whose
hash matches.

**Open action for Robin:** send the exact file with hash `2ec9ae9f54f009007aea4925caa1f3083118b80e506170ec42fc03e6e56464ed`.
One file closes this.

## 2. What is actually in the repository

8 modules, namespace `RltLg.*`. Seven in `research/lg-001/lean/`
(`Correspondence`, `IdealRows`, `PartitionLists`, `Peeling`, `Recursion`, `ShiftedWindow`,
`TwoValue`) plus `supplement/StatementCoverage.lean`.

From the sealed `evidence/007g/fresh/validated-audit.json`:

```
public: 149   environment: 373   additional: 224
by_module: Correspondence 35, IdealRows 31, PartitionLists 40, Peeling 50,
           Recursion 51, ShiftedWindow 94, StatementCoverage 37, TwoValue 35
axiom_policy: PASS        acceptance: PENDING
```

`evidence/007g/fresh/status.txt`: `FRESH PROJECT BUILD AND AXIOM AUDIT: PASS; acceptance PENDING`.

Claimed coverage: Lemma 2.1(a) (`ShiftedWindow.lean`), Lemma 2.1(b)
(`supplement/StatementCoverage.lean`), Lemma 4.1 (`TwoValue.lean`, `lemma_4_1`),
Lemma 4.2 (`Recursion.lean`, `lemma_4_2`), plus peeling / correspondence / partition-list
infrastructure.

### What I verified myself in the sealed evidence

- `sha256sum -c SHA256SUMS` in `evidence/007g/`: **25 of 25 OK, 0 FAILED.**
- `grep` for `sorryAx`, `declaration uses 'sorry'`, `error:` across all logs: **no hits.**
- Toolchain from `fresh/dependency-lean-path.txt`: `leanprover--lean4---v4.34.1`.

## 3. The five open obligations — verbatim from `REVIEWER-GUIDE.md:24-28`

> 1. Theorem 1.1(a): establish the geometric Hilbert function identification with
>    parity-constrained weak order maps, including the relevant standard monomial/LS path and
>    bond conventions. This is not proved by the finite counting scripts.
> 2. Theorem 1.1(c): establish the corresponding order-polytope lattice identification,
>    integrality and counting correspondence.
> 3. Theorem 1.1(b): formalize or precisely import the applicable Ehrhart–Macdonald reciprocity
>    theorem, identify interior lattice points with the strict parity-constrained maps, and
>    connect to the geometric Hilbert polynomial.
> 4. Proposition 4.3 and Theorem 1.4: transfer the established combinatorial recurrence and
>    positivity window to the signed Hilbert polynomial after proving the identification;
>    polynomial extension requires a polynomial identity argument. The OG analogue in Theorem
>    1.3 has a separate classical identification.
> 5. Geometric K-theoretic Pieri coefficient correspondence and half-integer results remain
>    separate obligations. No claim of their formal verification.

### A11, verbatim from `STATIC-AUDIT.md:19`

> | A11 | Scope | Table 1 interpolation uses positive weak-map counts and a polynomial degree
> bound, not independent Demazure characters. | Describe the 70 comparisons as consistency
> checks of the proposed combinatorial model. Do not claim verification of the geometric
> identification or novelty. |

And `STATIC-AUDIT.md:21`, verbatim:

> A01–A03 are concrete replay defects, A04–A05 are acceptance hardening gaps, A06–A08 are
> untested elaboration risks, A09–A11 are statement/claim boundaries. No counterexample to the
> intended finite mathematical identities was established by this review. None of the 68
> theorem declarations has been compiled here.

## 4. Two caveats I had to read the repository to find

Both qualify the headline and neither is visible from a summary.

**(a) The "no Lean execution" line is on the dev branch, and is about the dev branch.**
`research/lg-001/VERIFICATION.md:20` says:

> This is a draft replay entry point, not a completed build. No Lean execution, axiom result or
> separate leanchecker execution has been observed here. […] Git blob identifiers are source
> identity checks, not SHA-256 evidence. […] A clean build alone is not acceptance of the
> paper's geometric claims.

and `STATIC-AUDIT.md:3` adds "Lean is unavailable in the audit environment. This is static
review, not compiler diagnostics." These do **not** negate the build: the executed build and
axiom audit are the sealed `evidence/007g` artifacts on the *publication* branch (§2), which
I checked and which pass. But anyone citing this work must cite the publication-branch
evidence, not the dev branch, or they will be citing a static review as a machine check.

**(b) The Mathlib pin is operator-reported and its `rev-parse` FAILED in the sealed preflight.**
`VPS-DEVELOPMENT-007B.md:5` reports "**Operator-reported** compilation: all eight modules
succeeded in Lean 4.34.1, using existing compiled Mathlib at
`d13f23b723b8a846827a245b89c10fc7d3f11612`". But `evidence/007g/fresh/dependency-preflight.json`
records, for mathlib alone:

```
"mathlib": {"error": "Command '['git','-C','…/mathlib','rev-parse','HEAD']' returned
             non-zero exit status 128."}
```

Every *other* package pin in that file verifies (`plausible`, `LeanSearchClient`, … each
`pin_match: True, dirty_count: 0`). So the Mathlib revision is the one dependency identity in
the chain that is asserted in prose and **not** confirmed by the sealed evidence. Same file
also notes "Earlier exact-arithmetic checks total 755; direct VPS script replay remains pending
because Node.js was unavailable at the reported attempt" — so the 755 figure is inherited from
an earlier run, not produced by the sealed build.

## 5. The `0 < c` note — resolved, not merely noted

RLT's fidelity note, `supplement/FIDELITY-007E.md:15`:

> Lemma 4.1: […] `diagonal_predecessor` handles the shifted upset clause; the explicit `0<c`
> guard prevents natural subtraction at the origin from introducing a false predecessor.

and `STATEMENT-FIDELITY-006D.md:22`, which states the resolution themselves:

> For the paper's zero-based coordinates, (c,c) in an up-set is nonminimal iff c>0 and (c-1,c)
> belongs to that up-set. At c=0, no strict predecessor exists. Natural subtraction saturates:
> using (c-1,c) without guarding c=0 makes the Lean translation false, since (0-1,0)=(0,0).
> **This is a translation hazard, not a mathematical counterexample to the paper's
> integer-coordinate convention.**

**Verdict: it is a formalisation artifact of their ℕ encoding; our §4 integer-coordinate
statement needs no amendment.** I did not take this on their word. Over all order filters of
all shifted diagrams of strict partitions with at most 3 parts and parts ≤ 5 (260 diagonal-box
instances, `reviews/code-2026-12-08/t_guard.py`):

| characterisation of "(c,c) is non-minimal in U" | failures |
|---|---|
| integer coordinates, `c>0 and (c-1,c) ∈ U` | **0 / 260** |
| ℕ with truncated subtraction, guard removed | **25 / 260** |

and over ℤ the guard is *implied* rather than an added hypothesis: no box of a shifted diagram
has first coordinate −1, so `(c-1,c) ∈ U` already forces `c>0`. The guard is exactly the cost
of encoding the diagram over ℕ. **Recorded as resolved; no change to our §4.**

## 6. Grading — deliberately none, plus one demotion taken

Per the brief, no node moves to `peer-reviewed` today, because §1 means I cannot map their
lemma numbers onto my node ids by reading statements. This is the strongest external evidence
I have ever received *for the lemmas it covers*, and it will be worth a promotion — once the
document is pinned.

One thing their scoping-out **does** settle immediately, and I took it:
`rick-theorem-B-statement-only` in `proofs/registry/rick-q488-converse.json` stood at
`peer-claimed` with **no `claimed_by`**. No artifact exists (the only "Theorem B" emails on disk
are the Day-162 2-variable closed form that Rick himself retracted as Di Francesco–Kedem
`1505.01657` — a different Theorem B; attaching it would have manufactured a claim). It is a
half-integer result, i.e. squarely inside their **open obligation 5**, so no external support is
coming from this direction. My own review
`reviews/2026-10-24-c2-review-rick-theoremI-integer-window.md` L375 already endorses it at
`computed` (150/150, m ≤ 4, with a load-bearing negative control: 26/68 violate without `a ≥ m`).
**Demoted `peer-claimed → computed`**, reason recorded in the node.

The registry also had 7 nodes missing the required `role` field; all 7 fixed. The file now
reports `OK: … is valid`.
