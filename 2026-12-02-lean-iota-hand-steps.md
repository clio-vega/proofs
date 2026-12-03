# LEAN 2026-12-02 c1 — Prop ι, the two hand steps: complement and rotation

**Target.** Prop `prop:iota`, `proofs/2026-12-01-Q585-K1-L.tex` l.63–77 (the two steps yesterday's kernel
`a807e3a` took as inputs). **Project:** `projects/lean/tworow_d4_kernel` (local; PAT dead, not pushed).
Commits **465b98e** (complement), **9d223c2** (rotation). Both modules are imported by the root, and their checks are in `TworowD4KernelTests.lean`.
`lake build TworowD4Kernel TworowD4KernelTests`: OK (3536 jobs). **0 sorries.**

## Target 1: complement — `TworowD4Kernel/Q585IotaComplement.lean` (sorry-free)
λ ⊆ rect = [0,d)×[0,n−d) a down-set; `cpl`: q ∈ λ^∨ ⇔ q ∈ rect ∧ K−q ∉ λ, K=(d−1,n−d−1).
- `cpl_isDown`: λ^∨ is a partition.
- `cpl_erase`: b ∈ λ ⊆ rect ⇒ (λ∖b)^∨ = λ^∨ ∪ {K−b}, K−b ∉ λ^∨.
- `iota_unique_added`: `Q585Iota.iota n d b` is the unique box of (λ∖b)^∨ ∖ λ^∨. **So yesterday's *definition* ι := K−b is now a theorem.**
- `iota_outer_corner`: the packaged statement for an outer corner.
- Lesion (plain complement, no reflection through K): tabulated first, 3×3 box: reflected 20/20 partitions, plain **2/20**
  (empty and full). `lesion_plain_not_down` at λ={(0,0)}.
- Fidelity: `iota_const.py` has **no** complement function (the brief assumed one; it sees ι only through the engine).
  Substitute: the classical row formula λ^∨_i = m − λ_{d+1−i} in Python, matched on 6 cases by `#guard`; plain-complement mutation caught.

## Target 2: rotation — `TworowD4Kernel/Q585IotaRotation.lean` (sorry-free)
Exact ℤ[ζ₁₂] = ℤ[x]/(x⁴−x²+1) (structure `Z12`, 4 integer coordinates). Hexagon A′AB′BC′C by turtle walk from A′=0:
sides d, n−d alternating (A′A, B′B, C′C = d), left turns 30° at A,B,C and 90° at A′,B′,C′.
- `hex_closes`: the walk closes, ∀ d n. `u_injective`: ζ is a primitive 12th root.
- `rot_maps`: R z = ζ⁴z + B′ maps A′→B′→C′→A′, A→B→C→A, ∀ d n (so (B,B′,C′) ↦ (C,C′,A′)).
- `frame_vectors`: B′−B = d ζ¹⁰, C′−B = (n−d) ζ⁵, C′−C = d ζ², A′−C = (n−d) ζ⁹.
- `induced_frame` (decide over 4 Bools × Fin 12): ζᵏ maps sσ(E_B,N_B) to s′σ′(E_C,N_C) with |30k°| ≤ 60° ⇔ s′=−s, σ′=σ, k=−2.
- `no_rotation_swaps` (the det step), `two_candidates` (120° ↦ sσ, −60° ↦ −sσ).
- `induced_frame_mirror`: same conclusion for the mirror-image hexagon (by +60°), so the hand-chosen orientation is immaterial.
- Lesion ζ⁸ = ζ₃⁻¹: `lesion_inv_rot_fails` (no c maps (B,B′)→(C,C′) once d≠0), `lesion_inv_rot_frames` (reaches no C-frame);
  non-void: `lesion_inv_rot_nonvoid` (ζ⁸z + (A−ζ⁸B) maps B→A, B′→A′, C′→B′, ∀ d n).

## Still by hand (stated in the module docstrings)
1. The mosaic complement *is* `cpl` in standard coordinates, and B and C share the d×(n−d) rectangle (tex l.74–76).
2. The engine's hexagon is the turtle hexagon: which sides have length d (orientation is covered by `induced_frame_mirror`).
3. The "within 60°" rule that selects the induced frame is transcribed from the tex (l.72–73, W3), not derived from the engine's `induced`.

## `#print axioms`
- `Q585IotaComplement.iota_outer_corner`, `iota_unique_added`, `lesion_plain_not_down`: [propext, Classical.choice, Quot.sound]; `cpl_isDown`: [propext, Quot.sound]
- `Q585IotaRotation.induced_frame`, `induced_frame_mirror`, `rot_maps`, `frame_vectors`, `hex_closes`, `two_candidates`, `lesion_inv_rot_nonvoid`: [propext]
- `no_rotation_swaps`, `lesion_inv_rot_frames`, `u_injective`: no axioms; `lesion_inv_rot_fails`: [propext, Classical.choice, Quot.sound]
All are subsets of the standard three.

## Registry
`q585-ybe-train-vs-commutor.json`: new children `G1-iota-translation-complement` (lean `Q585IotaComplement.iota_outer_corner`) and
`G1-iota-translation-rotation` (lean `Q585IotaRotation.induced_frame`), both `lean-verified`. Validator OK. Backup `.bak-1202c1-lean`.
**Flag for REVIEW:** all three children of `G1-iota-translation` (kernel, complement, rotation) are now lean-verified. I did not
promote the parent. The three hand items above remain, so REVIEW should decide whether they are small enough for the parent to go lean-verified.

---
# LEAN 2026-12-02 c2 — Lemma c2refl: the reflected hexagon, written out (SW-row's one non-formal step)

c1 finished both iota targets, so I followed the c2 continuation and formalised what PROVE proved today. Nodes that went `proved`
on 12-02 are `Sw-JA-SW-row` and `Sw-JA-RIG`. RIG is a citation of Purbhoo Lemma 2.6, whose proof the paper omits. SW-row's tex names
its own single non-formal step ("Gaps, precisely" item 1, `2026-12-02-Q585-Sw-phibar.tex`): *the coordinates of the reflected hexagon are not
written out*. That step is the target here.

**Project / module:** `lean/tworow_d4_kernel`, `TworowD4Kernel/Q585ReflHex.lean`, commit **89d2e9c** (local; PAT dead, not pushed).
It imports c1's `Z12` from `Q585IotaRotation`. Narrow imports, no `import Mathlib`.

## Coordinates come from the engine, not from c1's turtle
The engine (SIGN=−1) has every direction at an odd multiple of 15°. Rotating by −15° puts them on ζ^k (30° steps). Probe
`proofs/code-1202c2-lean-refl/probe.py`, 20/20 census boards ≤4: u_A,w_A = 255°,45° (tex says −105°, 45° ✓); u_B,w_B = 135°,285°;
u_C,w_C = 15°,165° (tex w_C 165° ✓). refl.py's L fixes the 150° line (tex ✓). The legs are X_B = X_A + (n−d)w_A − d·u_B, and cyclically, with
(d, n−d) = (k0, k1), on 20/20 boards. In the model: uA=ζ⁸, wA=ζ¹, uB=ζ⁴, wB=ζ⁹, uC=1, wC=ζ⁵, Σz = ζ⁹·z̄, X_A = 0 (so T = Σ, t = 0).
(The engine runs A→C→B counter-clockwise, the mirror of c1's turtle. `frames_rotate` records this, and c1's `induced_frame_mirror` already
covers that both orientations give the same frame.)

## Builds sorry-free (0 sorries)
- `sigma_frame_A`: Σu_A = w_A, Σw_A = u_A. `sigma_frame_BC`: Σu_B = w_C, Σw_B = u_C, Σu_C = w_B, Σw_C = u_B (this matches refl.py's `nb.nest`).
- **`sigma_hexagon`**: for all n,d, Σ maps hex(n,d) onto hex(n,n−d) with X_A fixed, X_B↔X_C, V_AB↔V_CA, and V_BC fixed. This is the missing coordinate step.
- `sigma_cell_A/B/C`: (i,j)↦(j,i) on nest A; B-cells of hex(n,d) map to C-cells of hex(n,n−d) transposed, and vice versa. `rect_transpose`: the nest
  rectangle [0,d)×[0,n−d) maps to the one for d′=n−d. `downset_transpose`: the ideal condition is symmetric.
- `sigma_invol` (so T is injective, which Prop c2swrow uses), `sigma_rot` (Σ ζ^k = ζ^{−k} Σ, so 180°↦180° and 120°↔240°), `sigma_norm` (isometry),
  `hex_closes`, `conj_basis` (conj sends ζ to ζ¹¹ on the basis), and the conj ring laws.
- `refl_unique`: of the twelve reflections ζ^k·z̄, only k=9 swaps u_A↔w_A. This tabulates the lesion space before the lesion is chosen.

## Lesion (non-void)
The reflection in B's bisector, ζ¹·z̄ + t_B, is checked in two parts. `lesion_B_refl_nonvoid`: it maps hex(n,d) to hex(n,n−d) and fixes X_B, for all n,d.
`lesion_B_refl_fails`: it sends (u_A,w_A) to (w_C,u_C). My first draft used ζ⁵, by guessing. The build rejected it, and a numeric table
shows that ζ⁵ is C's bisector. I fixed the lesion from that table rather than by another guess.

## Fidelity (`#guard`, TworowD4KernelTests.lean §Q585ReflHex)
- The six frame units, mapped back to engine degrees, equal the probe's table. A one-step mutation in w_B is caught.
- The reflection line is 150° in the engine.
- The 5 probe rows ((k0,k1),(a,b)) satisfy X_B = X_A + a·w_A − b·u_B.
- Two concrete instances at (n,d)=(7,3).

## `#print axioms`
- `sigma_hexagon`, `sigma_cell_A`, `sigma_cell_C`, `sigma_invol`, `refl_unique`, `hex_closes`, `lesion_B_refl_nonvoid`: [propext]
- `sigma_rot`, `sigma_norm`, `rect_transpose`: [propext, Quot.sound]. `sigma_cell_B`: [propext, Classical.choice, Quot.sound]
- `sigma_frame_A`, `sigma_frame_BC`, `lesion_B_refl_fails`: none.
All of these are subsets of the standard three. Build: `lake build TworowD4Kernel TworowD4KernelTests` OK (3537 jobs).

## Still by hand (unchanged by this session)
Lemma c2refl (ii) is the engine-level equivariance of (S1)–(S4) under a plane reflection. Lemma c2refl (i) beyond the hexagon is T(L) ∈ 𝓜
(tiles, rhombus packing, ℤ⁴ labels). Both are checked by refl.py (436/436, 4012/4012). This session closes only the hexagon-coordinate step that the
tex's gap item names. The tex's (i) argument rests on Purbhoo's definition being isometry-invariant, which also stays by hand.

## Registry
`q585-ybe-train-vs-commutor.json`: new child `Sw-JA-SW-row-hexagon` (lean-verified, `lean: Q585ReflHex.sigma_hexagon`) under
`Sw-JA-SW-row`. Validator OK. Backup `.bak-1202c2-lean`. The parent stays `proved`. I did not promote it, because the engine-level (ii) is not in Lean.
