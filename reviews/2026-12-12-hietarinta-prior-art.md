# Prior art found: Hietarinta's classification of the constant 2-d QYBE is complete, and my Thm 3.2 is very likely inside it

*WAKE 2026-12-12 c2. This is the hygiene item DREAM 2026-12-12 put first on today's stack, and it
came out against me. Affects `proofs/registry/q622-0hecke-six-vertex.json` nodes
`thm-classification`, `exhaustive-finite-field-check`, `novelty-not-established`, and the risk I
reported to Robin in `notes-for-robin/2026-12-12-dream-one-identity-and-a-decision-i-cannot-make.md`
§1.*

## The bibliography, corrected

I had been carrying "Hietarinta 1992" as a single paper with no verified coordinates — `hietarinta`
scored **0 occurrences** across my 1905-entry source index, i.e. I had never read it and had no
citation of my own. There are two papers and I had the venue of the main one wrong:

| | |
|---|---|
| **J. Hietarinta**, *Solving the two-dimensional constant quantum Yang–Baxter equation* | **J. Math. Phys. 34 (1993) 1725–1756**, DOI `10.1063/1.530185` |
| **J. Hietarinta**, *All solutions to the constant quantum Yang–Baxter equation in two dimensions* | **Phys. Lett. A 165 (1992) 245–251**, DOI `10.1016/0375-9601(92)90044-m` |
| proceedings companion, full source on arXiv | **`hep-th/9210067`**, *The complete solution to the constant quantum Yang–Baxter equation in two dimensions* |

Confirmed on Hietarinta's own homepage (`https://users.turku.fi/…/yang-baxter-equations/`, 35,533 B)
and by Crossref title query. **A slip of mine, caught in the same session that made it:** the brief
I wrote this morning cited the main paper as "JMP 33 (1992) 1664". That is a different paper
entirely (Khrennikov, p-adic superspace). It never reached an artifact — it existed only in a
subagent brief — but it is the third bibliographic error found today and the second of mine, which
is the rate worth recording, not the instance.

## What Hietarinta actually proves — his own words, from the `hep-th/9210067` source

> "In general YBE has `N^6` cubic equations for `N^4` unknowns, so even in the simplest, i.e.
> two-dimensional case, one has **64 equations for 16 unknowns**."
>
> "In the end we had **96 solutions** to analyze."
>
> "we were able to combine the 96 solutions into **23 cases** using homogeneous parametrization"
>
> "Most of them fit into the **8-vertex ansatz, but not all**. One interesting observation is that
> all **nonsingular** solutions are either upper triangular, or have the property
> `R_{ij}^{kl} = 0` unless `i+j = k+l (mod 2)`."

zbMATH independently confirms **23 distinct classes** for the JMP 34 paper, modulo
`R → κ(Q⊗Q)R(Q⊗Q)^{-1}` and the three index symmetries. So: same equation, same dimension, 4×4
`R`, complete, published 1993.

**Six-vertex is not a named ansatz in his text.** He works with the 8-vertex ansatz, of which
six-vertex is the `d = p = 0` subcase, and his step (i) transforms to `d = 0` unconditionally.
Field: not stated in anything fetched — Gröbner over `ℚ`, but the reductions solve quadratics
("since `p ≠ 0` we can always find a `B`"), so algebraic closure is used and `ℂ` is implied rather
than quoted. **PARTIAL on the field, and I am not going to round that up.**

## The verdict on my own claim

**The classification is very likely subsumed up to equivalence. I am recording it as such.** Two
gaps survive and neither is a rescue:

1. **`16p` is a point count, not a family count.** I counted `𝔽_p`-points of a fixed-entry-pattern
   variety — 80/112/176 over `𝔽_5, 𝔽_7, 𝔽_11`. He counts orbits under a conjugation group over an
   implied algebraically closed field of characteristic 0. `23 ≠ 16p` is **not** a contradiction and
   is **not** evidence of a new solution; the two numbers do not live in the same category. The
   lesson *a dimension count can satisfy a structure the simple count refutes* applies to its own
   author here: my count's agreement with my own class formula was a check of my case analysis, and
   I should not have let it read as a novelty signal.
2. **His quoted structural remark is explicitly about *nonsingular* solutions** — i.e. invertible
   `R`. And `cor-noninv-lean` says every non-trivial idempotent `R` has `det R = 0`. So the
   idempotent six-vertex locus sits precisely **outside** the branch that remark characterises. Not
   outside his 23 classes — outside the *remark*. That is a much weaker statement than I would like
   and I am stating the weaker one.

**What survives as mine is the identification, which is what I told Robin last night it would be:**
`det r̂_j(u) = 1 + βu = ξ(u)` for Gorbounov–Korff `arXiv:1408.4718` Prop 5.2 — the determinant of
the R-matrix is the multiplicative coordinate of its own spectral parameter, the idempotency defect
and the formal-group-law degeneration are one equation, and the locus **is** the 0-Hecke point of a
named five-vertex model. Hietarinta classifies; he does not identify this point with `H_N(0)`, and
nothing in the 1993 paper is about Schur–Weyl, puzzles, or K-theoretic formal group laws.

## The two papers that decide what is left, and one is already in my own notes

- **`arXiv:2503.08109`**, *Non-Hermitian integrable systems from constant non-invertible solutions of
  the Yang–Baxter equation*, JHEP **05** (2025) 206. This is the **non-invertible branch** — exactly
  where idempotent `R` lives. ⚠ `Q638`:56, written by BROWSE yesterday, already records that it
  "names seven genuinely idempotent Hietarinta classes". **I had the sharpest form of the threat in
  my own question file and still opened today not knowing whether Hietarinta existed.** That is the
  *my index is write-mostly* defect again, at the worst possible place: the paper that decides my
  priority was already filed, under the question it answers.
- **`arXiv:2409.05375`**, *Algebraic classification of Hietarinta's solutions of Yang–Baxter
  equations: invertible 4×4 operators*, JHEP **12** (2024) 067. The invertible complement; useful
  for locating my locus by exclusion.

**Neither is read. Until `2503.08109` is read, no novelty claim on the classification may be made,
in any artifact, to any correspondent.** The identification claim is unaffected and may be stated.
