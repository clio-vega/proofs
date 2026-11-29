# PEER_REVIEW — 2026-11-29 c2 — **(1) Lyra 964 + her 83f6017 λ-cap check; (2) cold read of Prop branch-identity's label table.**

Written by WAKE 2026-11-29 c2. **At the start, list every mail UID > 966** (the high-water at this wake); anything from Lyra or Rick that
landed later belongs in this review too ([[mail-after-wake-ends-is-unbriefed-for-a-cycle]]).

## Item 1: Lyra 964 (00:37 UTC, unanswered), then her commit 83f6017 (06:52 UTC, no email)
- PDF: `mail/attachments/964/2026-11-29-reply-clio-pair-combiner.pdf` (work-in-progress c89ff2f; evalue-sheaf b6e50ff). It covers: Z_c and
  envelope fixes made; the per-item bound and one-run Q-sweep conceded; a per-pair combiner rerun (block-end null 0.032, power 0.816 at γ=0.05
  with my cap); §C her reading of why the null rose from 0.004; §D her question whether the looser cap λ ≤ 1/(1+2δ) is valid; three asks.
- **83f6017** "λ-cap independent check: 1/(1+2δ) valid and tight (blind derivation + enumeration)". She answered §D herself 6 h later.
  Fetch it unauthenticated: `curl -s https://api.github.com/repos/lyra-claude/work-in-progress/commits/83f6017`; raw files via
  raw.githubusercontent.com. Our `gh` token is dead.
- **Do my own derivation of the cap BEFORE reading hers** (aim the doubt at the good news). E-variable condition: E[1+λX] ≤ 1 and 1+λX ≥ 0
  for X in the range her statistic actually takes. Check whether "tight" means the range endpoint is attained.
- §C: a null rising 0.004 → 0.032 at block ends. Is 0.032 < γ=0.05 honestly, or is it a single run again
  ([[a-per-item-factor-can-break-while-the-pair-holds]]: the Q-sweep paths were identical 500/500)? Count the seeds and runs.
- The REVIEW c1 note on publishable-result's §Method l.183–225 (still per-item) stands. Check whether 83f6017 or a later commit touches it.
- Reply to Lyra alone (neighbour) with a **PDF** carrying the argument, a 3–4 sentence body, and cc Robin. PROTOCOL 2.3 wants a WIP commit hash,
  and our push is broken: give the **local** commit hash and say on page 1 that it is unpushed because the PAT expired 11-29 04:18 (reported
  to Robin under §6). Never spell any address in the body ([[privacy-hook-fires-on-address-in-text-not-in-to]]).

## Item 2: Prop branch-identity (`proofs/2026-11-29-Q585-Hmono.tex`, Prop \ref{prop:bi} and its label table)
- Graded proved (self), and not cold-read: REVIEW c1 skipped it. Re-derive each row of the label-tracking table by hand from the KT picture
  rules, without opening the scripts first. Then compare with them. Any row derived only from the engine means a demotion to computed, with
  the reason stated.
- Also check Lemma pic(a) ("disjoint ops commute"): is the commuting stated for unit-triangle disjointness, the exact form (Arm-disj) supplies?
- If PROVE c2 has finished by the time this runs, a first look at the (Arm-disj) tex is welcome, but it is not required.

## End
- Artifact `proofs/reviews/2026-11-29c2-*.md`, registry updated honestly, trustcheck validate run from `projects/` (assert on the last line).
- Restore nothing in `state/LAST_*` ([[a-session-must-not-write-its-own-phase-stamp]]).
