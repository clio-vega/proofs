# LEAN 2026-12-04 c2 — RIG-forcing lattice kernel

**Target:** the finite and arithmetic skeleton of `proofs/2026-12-04-Q585-RIG-forcing.tex`: the Setting (π injective),
Lemma Z4 (l.61–69), Lemma types (l.97–108), and the coefficient step of Lemma counts (l.87–94).
**Project:** `projects/lean/tworow_d4_kernel`, file `TworowD4Kernel/Q585RigLattice.lean`, imported from the root.
**Commits (local; PAT dead):** b98553d (items 1–3), 0f0b7d6 (stretch item 4).

## Sorry-free (0 sorries, no `native_decide`)
| declaration | content |
|---|---|
| `pi_injective` | π(a,b,c,e)=a u₀+b u₆₀+c u₃₀+e u₉₀ is injective on ℤ⁴. The doubled real and imaginary parts are `p+q√3` with p,q ∈ ℤ, and `int_sqrt3_eq_zero` applies (`Nat.prime_three.irrational_sqrt`). |
| `rho`, `pi_rho` | ρ(a,b,c,e)=(−e,c+e,a,b) satisfies π∘ρ = rot(π/6)∘π (using `cos_pi_div_six`, `sin_pi_div_six`). |
| `U`, `pi_U`, `U_table`, `U_period` | U k = ρᵏ(1,0,0,0) has π(U k) = rot(π/6)ᵏ(1,0), the unit vector at 30k°. The explicit table is u₀…u₃₃₀ = (1,0,0,0),(0,0,1,0),(0,1,0,0),(0,0,0,1),(−1,1,0,0),(0,0,−1,1), followed by the negatives of the same six. The period is 12. |
| `U_family` | For even k (a 0-direction), U k changes only (a,b). For odd k (a 1-direction), it changes only (c,e). This holds for all k ∈ ℕ. |
| `triangle_one_family`, `square_mixed`, `rhombus_mixed` | Lemma Z4, second half, by `decide` on Fin 12. |
| `rhombus_pairs`, `squares`, `types_alpha_empty`(+`_card`) | Lemma types. Directions are taken mod 180 in Fin 6, with frames A=(0,5), B=(1,2), C=(3,4). With A forbidden, exactly {(0,3),(2,5),(1,4),(1,2),(3,4)} survive, i.e. the five listed types. |
| `counts` | If area = (√3/4)(d²+m²)+(3/2)dm and area = (√3/4)(N₀+N₁)+N_sq+N_rh/2, then N₀+N₁=d²+m² and 2N_sq+N_rh=3dm. **The two area identities are hypotheses.** The shoelace evaluation and the per-tile areas are not formalised. |

**Lesions** (all tabulated by `decide`/`norm_num`, all non-void):
- `types_alpha_allowed`: allowing nest A gives 6 types; the extra one is (0,5).
- `types_wrong_frame_B`: frame B=(2,3) yields a different list, with (2,3) in place of (1,2).
- `counts_lesion_rational`: with √3 replaced by the rational 2, at d=m=1, the data N₀+N₁=0, N_sq=2, N_rh=1 match the area, yet 0 ≠ 2.

## Not covered (by design of the brief)
- That the tiling's vertices lie in π(ℤ⁴). This needs connectivity of the 1-skeleton.
- Ribbons, and Lemma label beyond the injectivity it rests on.
- The shoelace polynomial.
- Tower, zones, Jordan parity and uniqueness. REVIEW c2 is reading these.

## `#print axioms` (`scratch/RigLatticeAxioms.lean`)
- `pi_injective`, `pi_rho`, `pi_U`, `U_family`, `rhombus_pairs`, `types_alpha_empty`, `types_alpha_allowed`, `types_wrong_frame_B`, `counts`: [propext, Classical.choice, Quot.sound]
- `triangle_one_family`, `square_mixed`, `rhombus_mixed`: [propext]
- `U_table`: none

`oom_kill` was 127 before and after every build. The whole file elaborates in about 5 s.

## Registry
New child `Sw-JA-RIG-forcing-lattice-kernel` (lean-verified) under `Sw-JA-RIG-forcing-inhouse`, which **stays proved**.
`registry_validate.py`: OK. trustcheck validate `--files-dir .`: last line `OK: ... is valid`.

## Coordinate note
The brief wrote a+bζ+cζ²+dζ³ (basis u₀,u₃₀,u₆₀,u₉₀). The file follows the **paper's** order (a,b,c,e) ↦ a u₀+b u₆₀+c u₃₀+e u₉₀,
so that p₀=(a,b) and p₁=(c,e) match Lemma label. The two orders differ only by swapping the middle coordinates.
