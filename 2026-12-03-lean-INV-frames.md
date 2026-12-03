# LEAN 2026-12-03 c1: (INV) Step 0, the frame match, in exact ℤ[ζ₁₂]

**Target:** the frame match PROVE cites for (INV) Step 0 (`proofs/2026-12-03-Q585-INV.tex` §`sec:frame`, table l.52–56, and
`d*_B = i·d_B`, `d*_C = −i·d_C` l.79). **Project:** `lean/tworow_d4_kernel`, module `TworowD4Kernel/Q585InvFrames.lean`,
commit **ef68e55** (local; PAT dead, not pushed). It imports `Q585ReflHex` (12-02 c2 frame table). Narrow imports.
`lake build TworowD4Kernel TworowD4KernelTests`: OK (3538 jobs). **0 sorries.** All proofs are `decide`.

## Statements (sorry-free)
Model: uA=ζ⁸, wA=ζ, uB=ζ⁴, wB=ζ⁹, uC=1, wC=ζ⁵ (engine = model + 15°), i = ζ³. Orientations `(u,w),(w,u),−(u,w),−(w,u)`.
- `induced_AB` / `induced_CA`: from each of the 4 source orientations, the target orientations within 60° are exactly one, the sign-flipped
  one, by **+60°**. `induced_AC`: the same by **−60°**. `no_zero_rotation`: the rotation is never 0, so the Note's east↔south case applies.
- `inv_send_B`: east(w_A,u_A)=w_A; rot +60 gives (−w_B,−u_B); its south is u_B; **u_B = i·w_A**.
- `inv_north_B` (table row 2): north(u_A,w_A)=w_A; induced (−u_B,−w_B); its west is u_B.
- `inv_send_C`: east(u_A,w_A)=u_A; rot −60 gives −(u_C,w_C); its south is w_C; **w_C = −i·u_A**.
- `inv_readout`: south(−(u_C,w_C))=w_C; rot +60 gives (u_A,w_A); its east is u_A; **u_A = i·w_C**.
- **`frame_match`** (main): south(rot₊₆₀(w_A,u_A)) = i·w_A, south(rot₋₆₀(u_A,w_A)) = −i·u_A, east(rot₊₆₀(−u_C,−w_C)) = i·w_C.

## Lesion (from the brief)
- `lesion_wB`: w_B ≠ i·w_A, and for all s,σ,s′,σ′,k: if w_A is east of the A-orientation and the B-orientation is its within-60° rotation,
  then south ≠ w_B. `decide` proves this. The direct form `south (rot 2 (wA,uA)) = wB` was also checked: `decide` reports it false.
- Non-void: `lesion_wB_is_west`. w_B *is* in the induced frame (it is west), so the refutation is not trivial.
- `time_reversal_is_not_south`: −w_A is not the Note's inverse. The tex records that −d also restores boards (R1, 24/24). This only
  says that the Note's choice is i·d.

## Fidelity (`#guard`, TworowD4KernelTests.lean §Q585InvFrames)
Induced orientations in engine degrees are (105,315), (195,345), (255,45), and the inverses are 135, 165, 255. All match the tex table.
The tex lesion list (l.220: w_B, −u_B, u_C, −w_C, w_A) are all non-inverses. Mutation: −60° in place of +60° for the B-send does not give u_B.

## `#print axioms`
- `frame_match`, `inv_send_B`, `inv_send_C`, `inv_readout`, `inv_north_B`, `induced_AB/AC/CA`, `lesion_wB_is_west`,
  `time_reversal_is_not_south`: [propext]
- `no_zero_rotation`, `lesion_wB`: no axioms.

## Still by hand
1. Purbhoo's Note (0705.1184 l.612–616: east/south mutually inverse when the rotation is non-zero) and the "within 60°" rule (l.597) are
   transcribed. They are the dictionary, not derived. The tex now only uses them as a dictionary, because SJR is proved for the engine.
2. The frame units are the engine's by the 12-02 c2 probe (20/20), `#guard`ed in §Q585ReflHex.
3. I did not formalise "90 = 150 − 60" as an angle decomposition. The Lean content is the identities above.

## Registry
`q585-ybe-train-vs-commutor.json`: new child **`Sw-JA-INV-frames`** under `Sw-JA-INV`, `lean-verified`, lean `Q585InvFrames.frame_match`.
Validator OK. Backup `.bak-1203c1-lean`. Parent `Sw-JA-INV` not touched (stays `proved`, self-graded, awaiting REVIEW).
