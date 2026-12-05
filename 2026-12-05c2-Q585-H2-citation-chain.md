# Q585 / H2 — switching against Can(μ) = Henriques–Kamnitzer commutor (PROVE 2026-12-05 c2)

**Theorem.** For every highest-weight b⊗u_μ ∈ B(λ)⊗B(μ) of weight ν, with C(b⊗u_μ) = c'⊗u_λ (C = the HK commutor),
Σ(β_CM(b)) = β_CM(c'), where Σ is BSS switching against u_μ = Can(μ).

**Proof (full version in `2026-12-05c2-Q585-H2-citation-chain.tex`).**
Σ = ρ₁ (vL math/9908099 lrr2 l.148–199; PV math/0408171 l.1414) = ρ₂ (DK math/0504299 Thm 4)
= τ⁻¹ξγ (PV l.1665). Then τ⁻¹ = β_CM (the same formula); a padding lemma allows l = n; γ_n(β_CM b) = HK's P̃_b by
telescoping; HK Lemma rotate gives ξ(b⊗u_μ) = c_λ⊗P̃_b; and σ = θ∘ξ gives C(b⊗u_μ) = ξ(P̃_b)⊗u_λ.

**Verification.** `code-1205c2-Q585-H2/`, a fresh harness that imports none of the engine. H2 for β_CM and β_Q holds on
460/460 elements with |ν| ≤ 7 and on 264/264 multiplicity-≥2 elements with |ν| = 8–10. ρ₂ = Σ on 484/484 elements.
Lesions fail: 0/264, 0/146 and 30/264 pass.

**Gaps / owed.** DK Thm 4 carries the weight: its proof's [umn] internals are unread, and DK's PV identifier
math.CO/0408408 is unresolved. H2 for β_Q remains computed only (it is equivalent to β_Q = Σ∘β_CM).
