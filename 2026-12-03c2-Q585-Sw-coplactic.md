# Q585 / (Sw): [S] and [LS] closed (PROVE 2026-12-03 c2)
Full write-up: `proofs/2026-12-03c2-Q585-Sw-coplactic.tex` (builds, 7 pp). Code: `proofs/code-1203c2-Q585-Sw/`. Commit f92a3dd (local; PAT dead).

## Theorem (Thm main2)
Assume [J_A] in the form of Cor c2J: S_o = chi_*(j_G(P_o)) for every valid sending order o (chi a translation, j_G = outward
slides into G^{-1}(1), G^{-1}(2), ...). Then T = chi_*(j_G Y), W_B = f_2 f_1 T, and sh_M(y.X) = x_A ⊔ {q_0}, which is (L+)_b.
Both halves of (Sw) follow: (a) contested if q_0 precedes tau_x; (b) uncontested otherwise.

## Proof, in brief
- [LS] (Prop LS): van Leeuwen math/9908099 Thm 3.3.1 (lrr3.tex:265-270; proof l.279-340 read first-hand) covers the OUTER
  tableau. The involution Thm 2.2.2 carries it to the inner one: X(U,G)=(G',U') ⇒ X(G',U')=(U,G) ⇒ X(f_iU,G)=(G',f_iU').
- [S] (Lemma S): definitional in vL (Def 2.2.4 + Prop 2.2.3). Part (ii), in-house: vL's slide = the textbook slide with
  ties → vertical. If the standard rule moved west on a tie, two equal values would end stacked in one column, which
  contradicts compatibility.
- Conventions (Lemma word): our reading word is the reverse of vL's Semitic word, and our bracket f_i is vL Def 3.1.1.
- j_G = vL switching by Lemma D (11-13c2).
- f_2 f_1 T is computed from the weight (a',b) only. Neither (T1) nor Yamanouchi is needed: tau_x is the last 2 because it
  carries the top std label.

## Verification
check.py covers all 17921 skew SSYT of size ≤ 6 in a 4x4 box over {1,2,3}:
- C0 (conventions): 35842/35842
- C1 [S]: 98040/98040
- C2 [LS]: 196080/196080
- C3 (full rectifications): 7986/7986
- Lesions:
  - reversed bracket fails 13556 times;
  - tie → horizontal fails 14304/14304 informative cases.

## Step-3 answer
The coplactic route does NOT use (Comm), (Dich), (T1) or (L+)_{b-1}. (Sw) and (L) now rest on:
- [J_A]: MC, SW, SW-row, Lemma D, RIG, INV and chi, all proved, with INV and the switch chain self-reviewed only;
- Purbhoo Lemma 2.6 (stated without proof);
- vL math/9908099 (first-hand).

## Gaps / for REVIEW
- Class M vs "any mosaic" of Lemma (L): the m_0 edge case is unchecked.
- Lemma D's mirror sentence is written as a mirror.
- Self-graded only. H1-K1-L-Sw and H1-K1-L were NOT promoted.
