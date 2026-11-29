# Lemma fan — definitions, from the TeX (LEAN 2026-11-29 c1, Step 1)

Sources: NR = proofs/2026-11-20-Q597-no-repeat.tex, TM = proofs/2026-11-28-Q597-termination.tex.

| notion | TeX source | fixed uniquely? |
|---|---|---|
| φ, plane picture | NR l.58: φ(P)=z0 P0 + z1 P1, z0=e^{iπ/12}, z1=e^{-iπ/12}, tri(a,b)=a+bζ | yes |
| d_T, x(P) | NR l.61: d_B = φ(0,0,0,1)/|·| (45°), d_C = -φ(0,1,0,0)/|·| (-105°), x(P)=Re(φ(P) conj d_T) | yes |
| x-rule | NR l.63 (S1): min_{P∈H} x(P) = min_{P∈R} x(P) | yes (min over a union of polygons = min over tile vertices) |
| across edge | NR l.64 (S2): R has a unique x-minimal vertex v with an edge [v,v'] of R parallel to d_T | yes. "parallel" sign: v unique min ⇒ x(v'-v)>0, so ± is moot. At most one of R's two edges at v is parallel to d_T. |
| interior / on ∂H | NR l.64: "keep those containing the tile across [v,v']. Equivalently … [v,v'] is an interior edge of H" | yes (some fan tile has [v,v'] as an edge) |
| good / bad | NR l.119: "good (across edge interior, or undefined)"; l.120: "bad … has its across edge on ∂H" | **parenthetical, not a Definition**. Whether "good" includes the x-rule is implicit (NR's table is of x-rule-passing configs; TM (iii) says "pass the x-rule and are good"). Lean: good := x-rule ∧ (undefined ∨ interior); bad := defined ∧ ¬interior. The disjunction "bad or fails the x-rule" is the same either way, so (iii) is unambiguous. |
| allowed | TM l.91: η_T(u)≠0; NR l.71: η_B(a,b)=b, η_C(a,b)=a+b | yes |
| R, obtuse corners | TM l.49: R=[0,U0]+[0,U1], U0=(u,0), U1=(0,u); obtuse corners b+U0, b+U1 | yes |
| fillings (i) | TM l.89, l.96 (hand proof: tri keeps lattice, +60°; square switches, +90°; 210=60·2+90) | yes; generated in Lean from this rule |
| v* "obtuse endpoint of across edge" | TM l.91 | yes |

No notion needed a code-only tie-break. One REVIEW-grade remark: good/bad are defined only
parenthetically in NR l.119–120, and TM uses them without restating; worth a Definition in the tex.
