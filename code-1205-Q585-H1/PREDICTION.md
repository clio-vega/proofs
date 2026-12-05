# PREDICTION (written 2026-12-05 c1 before any run)
Census = common.census(N) (c>=2 cells). Q := rho^{-1}P (old B at A, old C at B, old A at C), engine rotation by 120 deg in Z^4.
R0 rotated board passes packed_at sanity on every nest cell: 100%.  (p=0.9; failure = engine frame bookkeeping, not math)
R1 g_of(Q) == kappa(P) after norm: 100%.  (p=0.85; risk: transpose/frame mismatch -> then the lemma needs a frame map)
R2a readout(Q,A,-,W) == Phi_G(P) = readout(P,B,-,W): 100% (rot-cov, p=0.9). R2b readout(Q,A,+,N) == Phi_G(P): 100% (G1, p=0.9)
R3 Phi_G(P) == Sigma_fresh(kappa P) inward, == outward j_{std kappa P}(u_mu): 100% (=H1, known 134/134, 449/449; p=0.95)
R4 Thm emb at Q with R=u_mu: one translation: 100% (p=0.9)
Controls (must FAIL somewhere, tabulated as informative counts):
 C1 Sigma_fresh(T') for T' != T in same cell equals Phi_G(P): 0 / informative (p=0.95)
 C2 wrong rotation (rho P: old C at A) g_of vs kappa(P): fails on >=1 (expect most) (p=0.8)
 C3 Sigma with tie->horizontal in inward slide: fails on >=1 board (p=0.8)

## Step 1 (g4k.py) — HONESTY NOTE: size<=5 was run BEFORE this prediction was written (473 X: all 458/458, hw 473/473,
## rev-bracket lesion fails 57/354, Sigma∘lw = Sigma 473/473). Pre-registered prediction for size<=6 (out of sample):
P-K1 Sigma(e_i X)=Sigma(X), Sigma(f_i X)=Sigma(X), Sigma(hw X)=Sigma(X): 100% (p=0.95; it is vL 3.3.1).
P-K2 brief's lesion "exponent -1" Sigma∘lw∘revrot is VOID: Sigma(lw X)=Sigma(X) 100% (forced by P-K1, lw in the same component).
P-K3 rev-bracket lesion: Sigma differs on >=10% of informative cases (p=0.85).
