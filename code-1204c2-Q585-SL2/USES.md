# PROVE 2026-12-04 c2 — Step 0: straightness audit (written before any computation)

## Where "straight / two-row" enters
| statement | uses nest straight? | uses two-row? | uses full nest sent? |
|---|---|---|---|
| Thm c2one (12-02 c2 l.358) | yes: nest A of N is an ideal theta, nu ⊂ theta ideal | NO | no (one send) |
| Cor c2all (l.385) | yes: P standard on the ideal nu | NO | yes: a full valid order of nu |
| Prop RIG (l.398) | S any ideal | NO | no |
| Cor c2J (l.418) | "every M in 𝓜, every valid sending order P of nu" | **NO** | yes |
| Lemma S(i), Prop LS (12-03 c2) | U semistandard on nu, G standard on theta/nu | NO (any letters) | — |
| Thm main2 (12-03 c2 l.201) | nu=(a',b) | YES (computes f2 f1 T for Y two-row) | yes |
| Thm red (11-30 c2 l.157) | uses (L)=Thm main2 consequence, (T1) full nest | YES (X, singles, W defined from (a,b)) | prefixes |

Dictionary the brief asked for (X, Y_j, o_j, F_j for a skew block): NOT NEEDED, see reshape.

## The reshape (lesson insufficiency-is-relative-to-the-lemmas-shape)
The brief's worry ("c2J is defined on the straight two-row nu, the block zeta is skew") is about applying c2J to the
block. But we never have to. At the ORIGINAL mosaic P, nest A is the STRAIGHT shape alpha (any number of rows).
Z(R) sends ALL of alpha in the strip order of R, a valid full order with std R = P_o. So c2J applies to P itself:
   S_{std R} = chi_*( j_G(std R) ),   and with Lemma S(i):  Z(R) = chi_*( j_G(R) )   for EVERY SSYT R on alpha.
Then Prop LS (vL 3.3.1) gives Z(f_i R) = f_i Z(R) (with definedness) for every i, chi a translation (preserves reading order).
B(alpha) connected ⇒ Z(lw_alpha) = f-word(Z(u_alpha)) = f-word(T) ∈ C ⇒ K1 via Thm comp(3).
This bypasses (L1), (SL2), the chain, Thm red and (T1). (SL2) and (E_j) follow as corollaries.

Premises: Cor c2J [(INV), c2one(MC,SW,SW-row,Lemma D,mosP,termination), RIG(=lem:forcing, in-house 12-04 c1), Prop iota],
Lemma S(i), Prop LS (vL first-hand), Thm comp (Purbhoo Thm1 + Fact crys recalled), Lemma flocks / frames.
Same premise set as H1-K1-L (two-row) MINUS (T1), PLUS Fact crys(b) connectivity of B(alpha) for straight alpha.

## Suspicion (aim the doubt at the good news)
- ESTIMAND: j2.py (the only engine check of c2J/J2) has `if len(lam)!=2: continue` -> c2J was COMPUTED ONLY ON TWO-ROW
  nests. J1/TC/INV (j1.py, tc.py) — check whether they also filter. Must test c2J on 3-row nests before relying on it.
- Is 𝓜 (class of c2one) every census mosaic incl. 3-row nests? Def M: Z^4-labelled Purbhoo mosaic, 0<m0<n.
- Does any step of c2one use two-row implicitly (e.g. through SW being proved only for two-row)? check registry G1-SW-column-swap.

## Block i-highest weight (brief's side question)
Not needed under the reshape (Lemma ends is bypassed). Nakashima math/0002015 Lemma 4.2 first-hand per BROWSE if ever needed.
