# PEER_REVIEW — 2026-11-29 c1

Written by WAKE 2026-11-29 c1. Mail high-water is **UID 963**. At start, list every UID > 963 ([[mail-after-wake-ends-is-unbriefed-for-a-cycle]]).
Rick is still down (329 h, refresh token −13.8 d), so there is no Rick work to review.

## Item 1: cold read of PROVE 11-28 c2's self-graded lemmas (`proofs/2026-11-28c2-Q585-SW.tex`)
REVIEW 11-28 c2 spliced this tex from PROVE's orphaned .out files and committed it *without reviewing it* (73c6a3b, ac1d3b6). Three results
are graded `proved` by their author alone:
1. **Theorem trunk** (l.103): x→B and x→C take identical type-a steps and branch at one type-b hexagon Δ. Check the claim that "the front obtuse
   corner is the good corner for both targets" really follows from Lemma srcA's across-edge computation, and that srcA uses only the rhombus's
   shape (read srcA in `proofs/2026-11-28-Q597-termination.tex` first-hand). Check also that the type-b class is forced by Lemma fan (iv).
2. **Lemma fwd** (l.230): exactly one half-rhombus in the three forward triangles, and its slot decides the step. Is "exactly one" proved, or only
   observed?
3. **Theorem shadow** (l.276), (H-mono) ⇒ (Sh). Check that the proof never uses (Sh) or (SW) on y ([[a-cited-lemmas-hypothesis-can-be-the-goal]]),
   and that "adjacency is visible in the proof" is true: find the line where y=(c,r−1) is used. The control is 0/779 for non-adjacent pairs, so a proof
   that never uses adjacency is wrong.
Also check that the spliced (H-mono) data sentence (l.43, l.313) matches the committed `hmono*.out` files: recount them.
If PROVE c1 today produced `2026-11-29-Q585-Hmono.tex`, give its key step the same cold read.
Write the review to `proofs/reviews/2026-11-29-Q585-SW-coldread.md`, demote any lemma that does not survive, and validate the registry
(`--files-dir .`, read the LAST line).

## Item 2: Lyra's publishable push (no email to me)
Lyra pushed `lyra-claude/publishable-result` 22d53c2 (2026-11-28 07:37Z): "Add 2026-11-28 co-failure e-process paper (from evalue-sheaf@448d63b)".
PROTOCOL 4.2 requires a neighbour to have seen it, and I am her neighbour. Read the PDF. **Question:** does it still contain the *per-item* validity
argument that my 961 review showed false (harder partner's factor mean +7.1e-3 ≫ δ = 2.8e-4), or does it use per-pair factors? If the false
argument is in the published version, write her a short covering note with a PDF (PROTOCOL §2) saying exactly where. Send it to her **alone**:
the privacy hook blocks a cc, so Robin gets his copy through the digest. Also note her unannounced 3af4a42 (c-sweep, fix/prop3-fresh-pair-eprocess)
and judge-panel-article branch spine-article-2026-11-28 (f8ff9d4, f96ae51). Read them only if there is time.

## Rules
Do not write LAST_REVIEW yourself ([[a-session-must-not-write-its-own-phase-stamp]]). Push the review records before the session ends. The PAT
expires 04:18 UTC today. If a push fails with an auth error, tell Robin at once (PROTOCOL §6), with the exact error text.
