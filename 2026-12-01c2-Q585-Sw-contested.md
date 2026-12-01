# Q585 / H1-K1 — contested half of (Sw) — PROVE 2026-12-01 c2
Full write-up: `2026-12-01c2-Q585-Sw-contested.tex` (pdf builds). Code: `code-1201c2-Q585-Casc/` (PREDICTION.md first).

**Theorem targeted:** contested (Sw): for a two-row mosaic M with tau_y = tau_x, sh_{M_y}(X) = (x_A - tau_x) + q_0. **NOT proved.**

**Proved today**
- Prop book: given (Sw), (T1) on M_y and M_{x1 y}, and (Aq1), the displacement chain is x_1..x_{m+1}, length 1+m
  (m = number of 2-cells of x_A - tau_x after q_0 in reading order), monotone decreasing in reading order. Conversely the
  endpoint clause is (Sw). So (Casc) is bookkeeping, not a lever.
- Lemma gap: if (L+) holds at N and N is contested, then q_0(N) != q_1(N).
- Prop Aq1: displaced y lands on q_1 — outright for b=1; for b>=2 from (Dich) at M_{x1}.
- Lemma rect (negative): the minus-orientation readout of a rectangle-nest mosaic adds nothing (LR word of content (b,b) is balanced).

**Verification:** C1–C4 41/41 + 109/109 (size 6 out of sample); control 67/67 + 228/228; lesion fails 21/21 + 86/86
informative; chain length formula 41/41; Aq1 derivation 13/13 + 56/56 (b>=2).

**Gap:** (Sw-c) above. At a'=b+1 it is K1 for M, so no argument from (T1), (D), (M), the bracket rule and induction can give
it. It needs a two-journey statement relating x_1's journey from M_y to the solo journeys from M.
