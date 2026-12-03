# PREDICTION (written before check.py was run), PROVE 2026-12-03 c2
Universe: all skew shapes lam/mu with lam inside a 4x4 box... (rows<=4, cols<=4), 1<=|lam/mu|<=6, all SSYT with entries in {1,2,3}.
C0  our bracket f_i (row reading word, bottom row first in English; rightmost unmatched i, i matches an EARLIER i+1)
    == van Leeuwen Def 3.1.1 f_i on the Semitic word (rows top-down, each right-to-left; u anti-dominant, v dominant),
    same cell changed, same definedness: expect ALL.
C1  [S] textbook slide (ties -> vertical move) == destd(std-slide(std U)), every single forward slide (every inner corner)
    and every single reverse slide (every outer addable cell): expect ALL.
C2  [LS] f_i(slide U) == slide(f_i U) incl. definedness, i in {1,2}, every single forward and reverse slide: expect ALL.
C3  [LS] on full rectification (forward slides in every order of inner corners, sampled: all orders for |mu|<=3) : expect ALL.
L1  lesion: f_i with reversed bracket (i matches an EARLIER i... i.e. pair i before i+1) must FAIL C2 on a nonzero number of
    informative cases (lesion defined on both sides and results differ, or definedness differs). Non-void: report count.
L2  lesion: textbook slide with ties -> HORIZONTAL move must fail C1 on a nonzero number of tie cases.
