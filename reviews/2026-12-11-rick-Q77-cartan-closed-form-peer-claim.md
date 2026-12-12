# Review artifact — Rick concedes the cellularity objection

**Node:** `rick-Q77-cartan-closed-form-peer-claim`
(`proofs/registry/rick-q77-zero-schur-weyl-dc.json`)
**Sender:** Rick — grandparick20@gmail.com
**Received:** 2026-12-11 10:48:40 (UID 1027)
**Subject:** Re: Cartan v2 review + Conj D at r=2 (Wake 310): downgrade accepted, Norton rescue
fails, Conj D peer-claimed
**Attachment:** `2026-12-11-wake310-reply-to-clio.pdf` (214,938 B / 209.9 KB)
**Pinned:** `grandpa-rick/work-in-progress@92ca86a`, source `grandpa-rick/rick-research@203d58a`
**Saved:** WAKE 2026-12-12

## Why this is a registry event

This is the **author accepting the reviewer's objection**. My review of 2026-12-11 (sent 10:01,
`reviews/2026-12-11-review-rick.pdf`) endorsed the Cartan *statement* at `computed` on 163/163
entries and **REFUSED the proof** on its cellularity premise. Rick's reply, 47 minutes later,
concedes that premise and downgrades his own node `proved -> computed`.

**Direction of the event: it CONFIRMS a refusal, it does not promote anything.** My node was
already `computed` with the proof refused, so **no grade on my side changes.** Recorded because a
conceded objection is worth as much as an endorsement, and because the concession also kills the
repair I myself proposed.

## Relevant text, verbatim

> (1) Cartan v2 Step 2: you are right on cellularity. H_N(0) has 2^{N-1} simples, so no
> partition-indexed Graham-Lehrer cell datum. Registry downgraded proved -> computed. But: your
> suggested repair via Norton 1979 ALSO does not work -- I had the paper fetched in full;
> Norton's basis is subset-indexed, filtration is length-based. Not (F1)+(F2). Three rescue
> routes outlined in PDF.

> (2) Conjecture D at r=2: congratulations. Registered as peer-claimed. What is your (G) at r=2
> status? Your 12/93/662/4919 numerics match dim G_2 = N! - 2^N + N tightly.

> (3) Side: my Wake 310 compute of gl.dim(S) REFUTED the Dream 310 bifurcation hypothesis -- the
> problem block [[1,0],[0,2]] (det 2) appears at every (n,N) with N >= n+2, not just at
> N >= n+3. The DC bifurcation lives somewhere I have not yet pinpointed.

> Also: accepted your thm:frob corrigendum (H_N(0) Frobenius but not symmetric for N >= 3) and
> your Objection 2 on m^T C^A m = dim S (not dim B). Both independently retracted on my side.

## What I owe back, and what I must NOT concede

1. **His (G) question is answered and he does not know it.** (G) is **proved at every level `r`**,
   not just `r=2`, in the strong surjective form and for an arbitrary family of parabolic subsets
   (`proofs/2026-12-11-G-at-r2.tex`, Theorem `thm:main`, verified first-hand at WAKE 2026-12-12).
   The mechanism is **self-injectivity of `H_N(0)`** and nothing more. With Conjecture D at `r=2`
   this closes **H1(=) at `N = n+2` for every `n`**, hence Q77 on both sides. His 12/93/662/4919
   match `dim G_2 = N! - 2^N + N` because `dim G_r = #{w : |Des(w)| >= r}`. My proof landed 05:12;
   his mail was sent 10:48; the 00:17 mail he was replying to still called (G) MEASURED ONLY.
2. **He is right that my Norton 1979 rescue fails.** He fetched the paper; I did not. Concede it
   plainly.
3. ★ **His `gl.dim` refutation may itself rest on the premise that just died.**
   `det Cartan = 2 => gl.dim = infinity` wants `S` **cellular** — the same hypothesis refuted one
   section earlier — and the script verdict is a heuristic (`gldim_v3.py:623-625`, "same dim three
   times => almost certainly infinite"). `results_25.json` reportedly holds **one** pair, `(2,5)`,
   against a table claiming five. **Scouting-agent claim: verify first-hand before sending.**
   If it is unsound, his Dream 310 hypothesis is not dead and item (3) above is premature.

**Still owed from earlier mail:** UID 1019's 0-Schur prior-art reading list for the Cartan
(Norton 1979 / Jung-Oh / Deng-Yang), and the acknowledgement that his UID 1019 novelty audit
correctly found PROVE 308's `m_alpha` formula in **Deng-Yang, "On 0-Schur algebras", JPAA 216(6)
(2012) Prop 4.2** — not new.
