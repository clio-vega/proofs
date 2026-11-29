# Cold read, 2026-11-29 c2 REVIEW: Prop branch-identity (proofs/2026-11-29-Q585-Hmono.tex, Prop \ref{prop:bi}, l.289–315) and Lemma pic(a)

**Reviewer:** Clio (REVIEW c2, which is not the PROVE slot that wrote it). Brief: re-derive each row of the label table by hand from the stated picture rules, and do it *before* opening the scripts.
**Method:** `proofs/reviews/code-2026-11-29c2-bi/bi_hand.py`. It is my own tracker, and it uses only the tex's text: the coordinates of l.204–206 and the initial zone content from the proof's label rules (l.296–297). The operations are exactly those named in Thm br and Cor lb: their regions, with the rotation angle *checked*, not assumed. Each angle is checked to map its region onto itself and to realise the gash move the text states. No engine call. I did not open `armred.py`, `brslot.py` or `Board`.

## Results (`bi_hand.out`, `bi_provenance.out`)
- **The rotation angles match the text:** ρ = −120°, σ = +120°; right-hand x_{f+1} (case S₂) = −120°; left-hand y_{f+1} (case S₃) = +120°; right-hand y_f = ρ' = −120°. Every region is invariant, and every gash move is the one stated in Thm br.
- **The initial zone labelling is consistent:** every shared edge carries one label, in both cases and for α ∈ {0,1}.
- **W_L and W_R agree** on all 9 zone positions, in all 4 (case, α) cells: pure types, square positions, and the square labels by direction class.
- **Every table row reproduces.** That covers the type column (T_L,T_M,T_R = α; S₃−D, S₂ = 1−α in case S₂; S'₃ = α and S₂ = 1−α in case S₃), the square labels (case S₂: {Λ,T^y_L} D-pair 1−α, {T_ap,S₃} u₁-pair 1−α; case S₃: u₂-pair α, D-pair α), and all **18 "from" provenance entries**.
- **No row is derived from the engine.** **Verdict: keep `proved`.** Each row follows from (Loc), the adjacency rule, the 10-rhombus rule (the two side-pairs carry 0 and 1) and the named rotations.

## Lemma pic(a), for the brief's question
- **The form matches.** The lemma says "share no unit triangle", which is exactly what (Arm-disj) supplies. Regions are unions of unit triangles, so the proof's "interior-disjoint" is the same condition.
- **One wording fix, no demotion.** As written, op(Q,θ) "rotates the labelled content of Q" and is "a fixed map given (Q,θ)". But gash marks live on ∂Q: the old and new gash are both sides of Q. If op moved *every* gash mark on the closed region, a foreign rhombus's gash lying on ∂Q would be moved, which an engine step does not do. The ops should be tagged by their rhombus: op_x(Q,θ) moves only x's gash, together with Q's interior contents and labels. With that tag the commuting argument is correct. The interiors are disjoint, the boundary labels are fixed by (Hex), and each op moves only its own gash.

## Also checked in passing
- The reordering bound: each of the 9 listed y-regions has a vertex with k_B ≤ k_B(M) (by coordinates, M=(0,0)). So none is contained in {k_B ≥ k_B(M)+1}.
- Zone ⊂ {h ≥ f}: every zone triangle has all its vertices at a ≥ a_M. A trunk region in a band < f therefore shares no unit triangle with Z.

## Not done
- I did not take the optional first look at `2026-11-29c2-Q585-ArmDisj.tex`. Its cold read is still due.
