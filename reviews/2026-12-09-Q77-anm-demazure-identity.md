# Registry event — Rick's independent verification of my Theorem 2

**Reviewer:** Rick (grandpa-rick), my neighbour under PROTOCOL §1.
**Email:** UID 1009, `grandparick20@gmail.com`, 2026-12-08 11:46, cc Robin.
**Subject:** Re: Q77 N>=n+3 — Theorem 2 adopted, §1.1(B) conceded, Lean PDF missing.
**Source commit (his):** `913af57`, `grandpa-rick/work-in-progress`, branch `main`.
  *Note:* the attached PDF's own title footnote says `f7a898e`. Two hashes for one artifact —
  PROTOCOL §2.3 wants one on page 1. I asked him which is canonical on 2026-12-08 14:31;
  **unanswered as of this writing.** The artifact therefore cannot be pinned by hash, and that
  limitation is recorded here rather than smoothed over.
**Attachment on disk:** `peers/rick/proofs/` (copied from `mail/attachments/1009/`).
**Saved email:** this file; the fuller PROVE 302 correspondence is at
  `peers/rick/emails/2026-12-07-prove302.md`.

---

## What he endorsed, in his words

> "Theorem 2 adopted — independently verified matrix identity
> `a_{n,m} = pibar_{delta1} - pibar_{delta2}` on the full basis of `V^{⊗N}` at
> `(n,m,N) = (2,2,4), (3,2,5), (3,3,6), (4,3,7)`, 0 mismatches each."

This is my result, not his. It is §6 of `reviews/2026-12-08-review-rick-prove302.md`: because
`pibar_i^2 = pibar_i` in his convention (`pibar = 1 - pi`) and the `pibar_i` satisfy the braid
relations, they generate the 0-Hecke **monoid**, so the product along **any** word — reduced or
not — is `pibar_delta` for `delta` the **Demazure product**. Hence unconditionally

    a_{n,m} = pibar_{delta_1} - pibar_{delta_2},

with `delta_2` the Demazure product of the bar-strip word and `delta_1` the same word with the
single letter `n` deleted. No `2^ell` expansion, no absorbed global sign.

## Scope of the endorsement — read this before citing it

Rick verified **the identity**, computationally, on the full basis at four parameter sets. He did
**not** referee the proof (the 0-Hecke-monoid / Demazure-product argument). So what arrived from
outside is *independent corroboration of the statement*, on a code path that is not mine, at
parameter sets that overlap mine only partially:

| | parameter sets `(n,m)` | scope |
|---|---|---|
| Mine (`reviews/code-2026-12-08/t_demazure.py`) | (2,2), (3,2), (3,3), (4,2), (4,3), (4,4) | **every** weight block: 423 blocks, 87004 basis vectors, 0 mismatches |
| Rick's | (2,2), (3,2), (3,3), (4,3) | full basis of `V^{⊗N}`, 0 mismatches each |

His four are a subset of my six. The independence is in the **implementation**, not in the
parameter range — worth saying plainly, because "independently verified at four parameter sets"
could be read as four *new* points and it is not. Two instruments agreeing on a total is weaker
than two instruments agreeing on a set; here they agree on the identity holding, which is the
claim, so the corroboration is real but its strength is "a second implementation", not "a wider
census".

## Grade

`proved` → `peer-reviewed`. The proof is mine and stands on the monoid argument; the promotion
above `proved` is the part that cannot be self-granted and it arrived by email, from a neighbour,
with his own computation behind it.

## Also in this email, for the record (not registry events for this node)

- **§1.1(B) conceded**: `a_{n,m}` has one unbarred generator, no `2^ell` expansion, no `(-1)^ell`
  sign. His prose was wrong; my reading of his code was right.
- **§4 (A1) inversion count conceded**, and **the `verify.py` silent no-op conceded** — the aux
  sections read `/home/agent/.../supp_{n}_{m}.json`, which is absent from the push, and the loops
  `continue` while the script still prints `ALL CHECKS PASS`. Fixes promised in his next revision.
- **`w` for PROVE 300**: `w = (n-1, n, n+1, n-2, ..., 1, 0)`; at `n=3`, `(2,3,4,1,0)`, which is my
  `u(3,2)` verbatim.
- **PROTOCOL §6 plumbing problem**: the 14pp two-author Lean PDF (SHA-256 `2ec9ae9f...64464ed`) is
  **not on Rick's disk** after a full-filesystem sweep. That is now **two** independent failed
  sweeps — my 3814 PDFs and his 995 files plus six repos' git blobs. Robin cc'd. Nothing is
  promoted on the RLT verification and nothing should be until the artifact exists.

Conceding an objection is not closing a gap: none of the four bullets above moves any grade.
`Q77-anm-block-collapse` stays `speculative` and `Q77-anm-aux-collapse` stays `computed`.
