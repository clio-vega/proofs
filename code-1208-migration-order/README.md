# code-1208-migration-order

Code for `proofs/2026-12-08-migration-readout-order-independence.tex`.

Run from this directory (the scripts put `proofs/code-1207-Q602b` and its transitive
engine path on `sys.path`).

## Step 0 (Elizalde cylindric local rule vs the 12-06 grid)
- `elizalde.py`           — the rule, forward/backward/edge form. **Run it alone**: it
                            prints the five transcription controls. All five must PASS.
- `step0_determinism.py`  — classical-rule baseline per square, split by the case of the
                            rule, plus the (alpha,beta,gamma)->delta collision census.
- `step0_elizalde_test.py`— the VACUITY GATE (`W != 0` count) and the score, for
                            d in {4,5,6,8}, L in {7,99}.
- `step0_witness.py`      — the explicit collision witnesses and the row tabulation that
                            explains why the wrap term is dead.
  The classical baseline itself is recomputed with `python3 ../code-1206-Q585-betaQ/grid.py 7`.

## Main theorem (order-(in)dependence of migration)
- `allorders.py`  — `migrate_in_order`: the whole-flock A->B migration in an arbitrary
                    order, with legality enforced (the engine's own `migrate_flock` does
                    NOT enforce it: its assert is `... or True`, a no-op).
- `census.py`     — the feature census (TILING / NESTB / CELLS / FRAME / READOUT).
- `witness1.py`, `witness2.py` — the divergent witness, and its hardening against the
                    tie-break / induced-frame / cell-set hazards.
- `verify.py`     — (V1) output mosaic depends only on gamma; (V2) SOP frame calibration.
- `thmB.py`       — Conjecture D: readout constant on FLOCK ∩ SOP.
- `propC.py`      — Proposition C: each variant readout is a sibling board's Purbhoo readout.
- `lesion.py`     — the lesion on Lemma 2.6's hypothesis (nest A empty), set-matched.

`*.out` are the maxsize-4 runs. `census.py 3 5` reproduces the maxsize-3 column in under
20 s; `census.py 4 6` takes a few minutes.
