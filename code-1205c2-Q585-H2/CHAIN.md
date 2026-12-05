# H2 chain — PROVE 2026-12-05 c2 (Step 0, written 15:00 UTC before any new computation)

Target (registry node `H2-switching-equals-commutor`): for every hw element b⊗u_μ of weight ν in B(λ)⊗B(μ)
(our word convention: word = read(b)·read(u_μ), rows bottom→top, crystal ops = `crystal.py` bracket),

    Σ(β(b)) = β(C(b⊗u_μ))      for β = β_CM (and, separately, β = β_Q),

where Σ = switching against u_μ (switch.py), C = C1 = ξ(ξc ⊗ ξb) (commutor.py).

## Our objects, read off the code (first-hand, today)
- **C1** (`commutor.py`): C1(b⊗c) = ξ_{whole}(ξ_c ⊗ ξ_b) with ξ = `xi_crystal` = the unique map on a connected
  component sending hw→lw and e_i ↦ f_{n-i}. This is HK math/0408114 l.1088–1094 verbatim:
  σ_{A,B}(a⊗b) = ξ_{B⊗A}(ξ_B b ⊗ ξ_A a). **Convention-robust:** if word xy ↔ y⊗x instead of x⊗y, the same code
  computes σ_{B,A}(c⊗b) = ξ(ξb⊗ξc) in the other reading, i.e. still the HK commutor. (Lemma conv, below.)
- **Σ** (`switch.py`): T outer on ν/μ, u_μ inner; cells of μ processed by decreasing u_μ entry, equal entries
  right-to-left; each is filled by an inward jdt slide of T; the vacated outer cell gets the u_μ entry.
  = BSS switching ζ(u_μ, T) read as "B's entries largest-first" (to be matched to BSS §2 / PV Prop swijeu).
- **β_CM**: recording matrix of β_CM(b) = transpose of b's (entry k+1 in row r ⇔ letter r+1 in row k of b).
- **β_Q**: Q-tableau of read(b)·read(u_μ), last |μ| entries relabelled by rows of Q(read u_μ).

## Route B links
| # | statement | source | grade at Step 0 | hypotheses |
|---|---|---|---|---|
| B0 | Σ = ζ(Can(μ), ·), outer output | ours vs PV l.1414–1425 ρ₁ def; BSS §2 | to match today | inner normal shape μ, outer LR on ν/μ |
| B1 | ρ₁ = DK Com under DK's SP_ℤ(λ,μ,ν) → LR(ν∖λ, μ) | DK math/0504299 Prop 3 (l.1616–1651) | proof is a SKETCH resting on PV §3.1 (⊛) + [umn] facts (S a = D(*a)), [umn] unread | integer arrays |
| B2 | Com' = HK octahedron (OR) commutor on DCFs | DK Prop 4 + Corollary l.1896–1936 | not yet read | real-valued, rotation h(i,j)=Com'(f)(n−j,n−j+i,n) |
| B3 | OR commutor = crystal commutor under HK's hive↔crystal functor | HK Thm `equiv` l.1139–1143 | statement ✔ (BROWSE), proof via hw elements agent-only | gl_n, hw elements |
| B4 | HK crystal commutor = our C1 | HK l.1088–1094 + Lemma conv | ✔ by reading the code today | all elements |
| B5 | **dictionary closure**: composite bijection hw(B(λ)⊗B(μ)) →(HK 7.4) hives →(DK) arrays →(DK l.1497–1540) LR tableaux equals β_CM or β_Q | HK Thm 7.4 + DK §§5,8 | **UNKNOWN — the chain proves H2 only for β_chain** | |

Route L stays shelved (BROWSE c2: leuajt's type-A ⇔ jdt statement is for ε-paths only; minuscule column steps unprinted).

## The hidden link (named at Step 0)
Even with B0–B4 first-hand, the chain yields Σ∘β_chain = β_chain∘C for the composite dictionary β_chain. Our
registry claim is for β_CM (and β_Q). So **B5 is a link in its own right**, not bookkeeping.

## Predictions (before running anything)
P1. Σ vs C or C⁻¹: void distinction — C is an involution (HK; DK Lemma l.1469), Σ is an involution (518/518). Not tested as a lesion.
P2. Σ agrees with C under BOTH β_CM and β_Q (already computed 518/518; the fresh harness will re-derive it). 95%.
P3. **New:** β_Q = Σ∘β_CM on every hw element (equivalently, given H2(CM), β_Q = β_CM∘C). 70%. If true, H2(Q) ⇔ H2(CM),
    and the β-question collapses to one dictionary.
P4. PV's BK-composite switching t̃_{r,m−r} (Prop `switch`, l.1263–1285) = our jdt Σ on all LR inputs. 90%.
P5. PV relation (⊛) z_{l+k} = z_k t_{l,k} z_l holds on our data (a check of my reading of the indices). 85%.
Lesions that must fail: (a) drop ξ on one factor of C; (b) t_{m−r,r} in place of t_{r,m−r} (wrong block direction);
(c) transposed factor order ξ(ξb⊗ξc) on the word read(c)·read(b) mis-assembled as read(b)·read(c).
