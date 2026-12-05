# Q585 / H1 — Purbhoo's swap = tableau switching (PROVE 2026-12-05 c1)
Full write-up: `2026-12-05-Q585-H1-composition.tex` (compiled). Code: `code-1205-Q585-H1/`. Commit 9958e54 (local).

**Theorem H1.** For all λ, μ, ν and f ∈ LR(ν/μ;λ): M(f) = Σ(f) (Purbhoo Cor 3.4 = BSS switching), for migration
as defined by the engine rule (S1)–(S4), including the figure-read tie rule.

**Proof (composition).** Let P = κ⁻¹(f) and Q = ρ⁻¹P. Then
Φ_G(P) = R_iii(Q) [rot-cov] = R_ii(Q) [G1] = Z_Q(u_μ) [Lemma flocks] = χ_*Σ(std g(Q)) [Cor c2all/c2J at Q]
= χ_*Σ(std κP) [Lemma gk: g(ρ⁻¹P)=κ(P) exactly] = χ_*Σ(κP) [Lemma A].
New lemmas: rotM (class 𝓜 closed under ρ^{±1}), covariance (general form), gk.
Not used: K1, G3, G4, G4-with-K, vL [LS], crys(d), c≥2, row counts.

**Corollaries.** Cor 5.3 (G3, direction ρ⁻¹): R_ii(ρ⁻¹P) = Σ(hw revrot R_ii P) = Φ(R_ii P). This uses H1 + K1 +
G4-with-K, and G4-with-K is proved here from vL Thm 3.3.1 applied to the outer factor.

**Verification.** Fresh Σ. Size ≤5: 134/134 on every link. Size 6 (out of sample): 449/449 on every link, 212 cells.
Controls: C1 0/526, wrong rotation 7/449, tie lesion 54/449. G4-with-K: 1402/1402; reversed-bracket lesion fails 196/1008.
The brief's Σ∘lw lesion is void.

**Gaps.** None in the chain. Inherited: everything is self-reviewed only. Fidelity to Purbhoo's prose rests on
`tie-break-interpretation` (computed). Lemma A carries the recalled fact that slides preserve semistandardness (Fulton §1.2).
