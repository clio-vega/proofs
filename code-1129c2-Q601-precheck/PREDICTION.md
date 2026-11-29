# Q601 pre-check — PREDICTION (written before any run), PROVE 2026-11-29 c2
Instrument: characters by Murnaghan-Nakayama (beta-number bead moves), exact Fractions; NO commutor code.
  c^nu_{mu mu} = <s_mu^2, s_nu>,  d = <p2[s_mu], s_nu> = c(+) - c(-),  c(+-) = (c +- d)/2.
  eps2(nu) by domino removal on the diagram (independent of the bead code), all removal orders for |nu| <= 8.
Predictions: (P1) c, d integers, c = d mod 2, |d| <= c everywhere (|mu| <= 4).  (P2) d != 0 => sign d = eps2(nu)
(Littlewood/Rush; the check validates conventions); d = 0 whenever the 2-core of nu is nonempty.  (P3) closed form
h2[e_k] = sum_{j even} s_{(k+j,k-j)'} for k <= 4.  (P4) decisive case mu=(2,1), nu=(3,2,1): c = 2; I guess d = 0
(c(+)=c(-)=1), ~55%.  (P5) eps2 independent of removal order: 100%.

## Results (precheck.out)
P1 155/155. P2: sign d = eps2(nu) 56/56 nonzero d; nonempty 2-core => d=0 13/13. P3 closed form k=1..4: 4/4.
P5 155/155. Dimension control 10/10 mu. P4: d=0 at mu=(2,1), nu=(3,2,1) as guessed, but TRIVIALLY: (3,2,1) is a 2-core
(eps2 = 0), so it does not test the sign.  Multiplicity-2 rows (|mu|<=4): all five have d=0 (c(+)=c(-)=1); two of them
((3,1),(4,3,1)) and ((2,1,1),(3,2,2,1)) have EMPTY 2-core and eps2=-1, d=0.
