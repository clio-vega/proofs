# PROVE 2026-12-01 c2 — (Casc) falsifier. Written BEFORE casc.py is run.
Population: swap1.py's (two-row nest A, base M_i, x=x_i first top, y eastmost single), contested = tau_y==tau_x.
Order A = x y x_{i+1}.. (G1), order B = y x x_{i+1}.. (G0). l1(k), l0(k): landing of top k in A, B.
Chain: start at x (l1=tau_x); next = the top k whose l1 equals the current top's l0; stop when l0 not an l1-value.
C1 every moved top (l0!=l1) lies on the chain (no extra cycles; "no top moves twice")     p=0.75
C2 chain endpoint == q0                                                                    p=0.85 (forced if C1 + Sw)
C3 chain tops are sent in increasing order (each link displaces a LATER top)               p=0.8
C4 chain boxes monotone in reading-word order of T_M                                       p=0.6
C5 (stronger) each link is a contest: at the board B_j just before top j is sent in order B,
   solo(j) == solo(k) == l1(k), k the top it displaces                                      p=0.4
Control: uncontested => chain empty (no top moves) : must be 67/67 (Comm)                 p=0.97
Lesion: endpoint == LEFTMOST unmatched 1 of T_M: must fail. Tabulate #contested with
   leftmost != rightmost first (if 0 the lesion is void).                                  P(lesion fails on >=1)=0.9
Replication: x lands on q0 directly 94/150 (sizes<=6 combined, 41+109).
C5 as written is ILL-POSED when x_k is not an outer corner at B_j (solo journey of a non-corner gets stuck); counted separately.
RESULT size<=5 (41 contested, 67 uncontested): C1 41/41, C2 41/41, C3 41/41, C4 41/41 (always DEcreasing in reading order),
  C5 29 vacuous (chain length 1) + 12 ill-posed, 0 informative; control 67/67; lesion holds 20/41 = exactly the 20 with one
  unmatched 1; fails 21/21 informative. Replication: x lands on q0 directly 29/41.
RESULT size 6 only (109 contested, 228 uncontested): C1-C4 109/109; C5 65 vacuous + 44 ill-posed; control 228/228;
  lesion holds 23/109, fails 86/86 informative. Direct 65/109 (total 94/150, replicates c1). Chain lengths {1:65, 2:44}; never >=3.
  Boards after the pair, and after all of X, differ 41/41 (diff.py 5: 16..40 tiles differ after the pair).
POST-HOC (proved in the tex): C1-C4 are FORCED by (Sw) + (T1) on M_y and M_xy + (L+)_{b-1}. So the falsifier could only
  have failed through C2 (= Sw). It is a test of (Sw), not of a cascade mechanism.
## P6 (post-hoc consequence, checked as a guard on the derivation): chain length = 1 + #{2-cells of x_A - tx after q0 in reading order}. p=0.95
RESULT P6 size<=5: 41/41.
## P7 (before run): contested at M => with w=word(T_M - tx), d2 = last 2 of w: last unmatched 1 of w ignoring d2 == q1(M). Also (b>=2) tau_y(M_x) == q1 and tau_y(M_x) != tau_x2(M_x). p=0.9 (derived in the tex, bracket only)
RESULT P7: size<=5 contested 41 (b=1: 28, b>=2: 13): bracket 13/13, tau_y(M_x)=q1 13/13, uncontested at M_x 13/13, tau_x2(M_x)=d2 13/13. Size 6 only: 109 (b=1: 53, b>=2: 56): 56/56 on all four.
