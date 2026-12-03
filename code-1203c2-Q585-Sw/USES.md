# USES.md: what Thm main (proofs/2026-12-02-Q585-Sw-phibar.tex, l.83-117) uses of [S] and [LS]
Written at Step 0 of PROVE 2026-12-03 c2, before relying on any source statement.

## The slide sequence j (from Cor c2J / c2all)
- j = (translation by -K-(1,1)) o j_G, with j_G(P) = the REVERSE (outward) slides of P into G^{-1}(1), G^{-1}(2), ... in order.
- Domain: tableaux on the STRAIGHT shape nu=(a',b) (two rows). Target: a skew shape (landing region Sigma).
- So j is a sequence of outward slides into FIXED cells. It is applicable to every filling of nu (the target cells do not
  depend on the entries), so the tex's "applicability" remark (l.102-104) is void for this j.
- [J_A] itself speaks only of STANDARD P_o: S_o = j(P_o).

## [S] as used
- Applied to semistandard U in {Y, f_1 Y, Z = f_2 f_1 Y}: straight shape nu, entries in {1,2,3}, at most 2 rows.
- Needed identity: readout labels = phi_U o j(std U) equal "j(U)", where phi_U is destandardisation by wt(U).
  I.e. std(j(U)) = j(std U), with std ordering equal entries WEST TO EAST (increasing column),
  for OUTWARD slides only.
- Note: if j(U) is DEFINED as phi_U o j(std U) (van Leeuwen's semistandard switching), the identity is definitional and the
  proof needs no textbook semistandard slide at all. The textbook tie rule (equal -> vertical move) is needed only to
  connect with code that slides semistandard tableaux directly.

## [LS] as used
- j(f_2 f_1 Y) = f_2 f_1 j(Y), including definedness: f_1 on Y (defined, computed directly), f_2 on f_1 Y (defined, computed directly).
- So: f_1 and f_2 only; alphabet {1,2,3}; the tableau being slid is the INNER one (straight, slid outward),
  not the outer one. Skew target shape.
- f_i convention of the tex: reading word = French rows top to bottom, each row west to east (= English row reading word,
  bottom row first); f_i changes the rightmost unmatched i, an i matching an earlier unmatched i+1.
- Also used: f_i preserves shape (trivially: it changes one entry).
