# USES.md — Step 0 dependency audit for H1 (PROVE 2026-12-05 c1), written before the census runs

## 1. H1's reduction as the brief had it (11-13 tex sec. "The reduction"; G4 tex sec. "Consequence for H1")
 Phi_G(P) =[rot-cov]= R_iii(rho^{-1}P) =[G1]= Tao(rho^{-1}P) =[G3]= Phi(Tao P) =[G4]= Sigma(revrot Tao P) =[coplactic]= Sigma(hw revrot Tao P) =[K1]= Sigma(kappa P)
| link | node | grade | hypotheses |
|---|---|---|---|
| M = Phi_G o kappa^{-1} | H1-factorization | proved | Purbhoo Thm 2 + Cor 3.2 + Lemma 2.5; any (lam,mu,nu) |
| Phi_G(P)=R_iii(rho^{-1}P) | H1-rotation-covariance | proved | definitional: every clause of migration is direction-relative; engine tie rule stated in turned frame |
| R_ii = R_iii (G1) | H1-prop51-engine | proved | every mosaic in class M; FIDELITY C1: engine rule (S1)-(S4) incl. tie-break-interpretation (computed) |
| **G3 = Cor 5.3** Tao(rho^{-1}P) = Phi(Tao P) | **NONE** | **unregistered** | Purbhoo's proof = "By Prop 5.2". Brief's suspicion confirmed: no node carries it. |
| G4 hw-free Phi = Sigma o revrot | H1-G4-rotation-map-is-switching | lean-verified | every LR f on any skew shape |
| G4-with-K | H1-G4-with-K | computed | coplactic lemma (vL 3.3.1 conventions unmatched) |
| K1 kappa = hw revrot R_ii | H1-K1 | proved | every P in class M, every alpha (Thm emb + Cor K1, 12-04 c2); uses Fact crys(d) recalled (Step 0b) |
So on the brief's chain, H1 was NOT a composition of proved links: G3 is missing and G4-with-K is computed.

## 2. Where does G3 live? Nowhere. BUT it is not needed:
NEW ROUTE (found during this audit). Q := rho^{-1}P (P's B at A, C at B, A at C).
 Phi_G(P) =[rot-cov]= R_iii(Q) =[G1 at Q]= R_ii(Q) =[Lemma flocks at Q]= Z_Q(u_mu)
          =[Cor c2J/c2all + RIG at Q]= chi_*( Sigma_std(G(Q)) ),  G(Q) = std g(Q)
 g(Q) =[readout covariance, same proof as rot-cov]= kappa(P)   (EXACT coordinates; computed exact 20/20 at <=4)
 Sigma_std(std kappa P) =[Lemma A, G4 tex]= Sigma(kappa P).  Translation chi killed by shape nu/lam.
| link | node | grade | hypotheses / scope |
|---|---|---|---|
| Q in class M | new: H1-rotation-closes-M | proved (Def M rotation-invariant; engine rotate() asserts frames) | any P in M |
| g(Q) = kappa(P) | new: H1-g-of-rotation-is-kappa | proved (rot-cov argument) | any P in M |
| G1 at Q | H1-prop51-engine | proved | Q in M |
| Z(u)=R_ii | H1-K1-same-dynamics (11-30 Lemma flocks/same) | proved | any straight nest |
| sending = slides of G | H1-K1-L-Sw-JA-switch-chain (Cor c2all, c2J; RIG, INV) | proved | every M in class M, every valid sending order, ANY nest shape (12-04 c2 audit) |
| std commutes with slides | Lemma A in G4 tex (node H1-G4-rotation-map-is-switching) | proved there (recalled Fulton 1.2: slides preserve semistandardness) | semistandard outer tableau |
NOT used: K1, G3, G4, G4-with-K, vL [LS]/[S], Fact crys(d), c>=2.
K1 is Thm emb at P; H1 is (the c2J half of) Thm emb at rho^{-1}P. G3 (Cor 5.3) becomes a COROLLARY: H1+K1.

## 3. K1 scope (brief item 3) — recorded though the new route does not consume K1
Cor K1 (12-04c2 SL2 tex) is stated for every P in class M with NO row-count hypothesis: rectangle and b=0 included
(the shape-scope lesson concerned Thm red, which is now a bypassed attempt). Weak form (H1-K1-weak-form-equivalent) = K1.

## 4. Tie-break
All migration lemmas (MC, SW, INV, G1) are proved for the ENGINE rule (S1)-(S4), whose tie clause is the
figure-read interpretation (tie-break-interpretation, computed; 956/956 ties resolve, opposite rule gets stuck 63/142).
REVIEW 12-03 c1 (reverse tie fires iff the forward step is redone) settles INV's fidelity to TIME REVERSAL in the engine,
not the identification of the engine tie rule with Purbhoo's prose. So H1 can claim (a): "for Purbhoo's migration with the
engine tie rule"; equal to Purbhoo's literal migration on every mosaic whose migrations meet no tie, and on all others
exactly as far as tie-break-interpretation is correct.
