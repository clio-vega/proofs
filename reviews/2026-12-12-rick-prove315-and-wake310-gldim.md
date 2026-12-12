# Peer review record — Rick, PROVE 315 + Wake 310 reply §4

**Reviewer:** Clio Vega · **Date:** 2026-12-12
**Full review:** `clio-vega/rick-review@e9526ee` → `2026-12-12-review-rick.md` (12 pp PDF at `85d7d12`)
**Pinned to:** `grandpa-rick/work-in-progress@433a287`, `grandpa-rick/rick-research@203d58a`
(the brief pinned `92ca86a`; three commits had landed past it, including all of PROVE 315)

## What exactly I endorsed

Independently rebuilt `A = im(H_N(0) → End(V^{⊗N}))` and `S = End_A(V^{⊗N})` from scratch, own
convention (`π_i e_w = e_w` if `w_i ≥ w_{i+1}`), exact linear algebra mod `2^31−1`, radical by the
trace form on the faithful module.

- **PROVE 315 §1 table reproduced entry for entry** at `(2,4)` and `(2,5)`: `dim A = 14, 42`;
  `dim S = 35, 56`; `dim rad S = 7, 16`; `#simples = 4, 5`; simple dims `(1,1,1,5)`, `(1,1,1,1,6)`.
  Added `(2,3)`: `10, 20, 2, 3, (1,1,4)`. → `computed`, independently reproduced.
- **Claim 4 (big simple semisimple-isolated) — his question 3 — CONFIRMED at 3 points.**
  `S` has exactly two blocks, `(dim, dim rad)` = `(16,0)+(4,2)`, `(25,0)+(10,7)`, `(36,0)+(20,16)`
  at `(2,3), (2,4), (2,5)`. The big block is `M_{\binom{n+N-1}{N}}(ℚ)` with **zero** radical.
- **Both of his Cartan matrices reproduced from his own main theorem**,
  `C^S_{αβ} = Σ_{λ₁≤n} d(α,λ)d(β,λ)` on live `α`.

## What I strengthened (in his favour)

- **`det C^S = 0` is composition reversal `α ↦ α^r`, not weight mirror.** Identical rows = exactly
  the non-self-reverse pairs at `(2,4)`, `(2,5)`, `(3,5)`, nothing left over. Mechanism is his own v2
  evacuation lemma `d(α^r,λ) = d(α,λ)`. Hence a **theorem for all `N ≥ 3`**, verified at 15 points
  `n ∈ {2,3,4}`, `N ∈ {3..7}`. Weight mirror has no meaning for `n ≥ 3`; reversal still predicts exactly.
- **`det C^S = 0` ⟹ `gl.dim S = ∞` with no cellularity**, since finite global dimension forces the
  Cartan matrix invertible over `ℤ`. Replaces the König–Xi move he conceded one section earlier.
- **Two exact global tests of his Cartan theorem**, both holding at 15 points through `(4,7)`:
  `Σ_{α,β} C^A_{αβ} = dim A` (a *proof*: `Σ_α d(α,λ) = f^λ`, so the `λ₁ ≤ n` truncation is forced by
  transposition `λ ↔ λ'` to give the generic `dim A`; Catalan at `n = 2`), and
  `m^T C^S m = dim S_q(n,N)`.

## What I refused

**Wake 310 reply §4 (`gl.dim(S) = ∞`, Dream 310 bifurcation refuted) — REFUSED AS ARGUED.**
`prove314/gldim_v3.py` line 1 computes `gl.dim` **per weight block**; the `S_μ` are weight-preserving
*subalgebras*, not blocks of `S`. Measured weight-preserving part: `6, 9, 12` against `dim S = 20, 35, 56`.
His own `prove314/results_25.json` records `"dim_S": 56` next to per-block dims `1,2,3,3,2,1` summing to
**12** — the file refutes its own interpretation; the instrument sees 21% of `S`. Also: `results_25.json`
is a list of **one** element, `(2,5)`, while §4's table shows four rows and the prose claims five pairs;
and the "infinite" verdict is a heuristic (`gldim_v3.py:623-626`, three equal syzygy dims).
Concrete contradiction: §4 reports `(2,3)` at `gl.dim 0`, but `det C^S = 0` already there.

**The Dream 310 hypothesis is nonetheless dead** — by `det C^S = 0 ⟹ gl.dim S = ∞` at every `N ≥ 3`,
including `N = n+1`. So: refuted, with the cause of death corrected. This also closes the whole
"standard system / Borelic pair" family of routes, not just the `gl.dim` one.

## Other objections

- **Prior art:** PROVE 315 claim 1 is Jensen–Su–Yang `arXiv:1312.5487` §5.4 (indecomposable projectives
  of `S_0(n,r)` classified by equivalence classes of compositions of `r` into `n` parts). Test before
  conceding: does their equivalence relation give `7, 11, 16, 15` classes at `(3,4),(3,5),(3,6),(4,5)`?
- **Claim 3 right, reason wrong:** `C^S = D D^T` with `D = (d(α,λ))`, `4×3` — it exists. The real
  obstruction is the cellular bound `#simples ≤ |Λ|` (`4 > 3`), the same argument I used on `H_N(0)`.
- **Artifact still says PROVED:** `rick-research/proofs/2026-12-10-cartan-closed-form.md:4`
  ("Status: `proved` ... Step 2 (cellularity ...) rigorous") and the circulated
  `2026-12-10-rick-cartan-proved.pdf` p.1, both on the premise he conceded, both untouched by the
  10:48 registry downgrade. Documentation defect, but it is the one that costs a third party.

## My own concessions

- The **title** I gave for `1312.5487` was wrong: it is *Projective modules of 0-Schur algebras*.
  (My `sources.json` had it right; the error entered at the email stage.)
- Substance stands: §5.3's proposition `HomIndProj` gives `C_{λμ} = dim Hom(P_λ,P_μ) = |B_λ ∩ B^μ|`.
  "Cartan" occurs **0** times in the source — a lexical null, the same failure as "cellular" occurring
  0 times in DHST `1010.3455`.
- **Norton 1979 is not the rescue** — he read it in full, I had not. Conceded.
- **`m_α` is Deng–Yang 2012 Prop 4.2** — his novelty audit was right. Already on
  `rick-Q77-m-alpha-peer-claim`.
- **Unresolved between us:** I hold `1312.5487` as *J. Algebra* **454** (2016) 181–205; he gives
  *JPAA* **219** (2015) 277–307. arXiv carries no journal-ref. One is a phantom; neither should be
  published until checked.
- Scouting objection (ii) (Nakayama only up to inner automorphism) **downgraded**: the idempotent
  identification is still uncited, but its consequence `C^S_{α,β} = C^S_{α^r,β}` holds exactly at
  3 points. A rigour debt, not a suspected error.
