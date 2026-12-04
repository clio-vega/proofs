# USES of Purbhoo 0705.1184 Lemma 2.6 (one empty nest) — PROVE 2026-12-04 c1, Step 0

| consumer | empty nest | needs | over |
|---|---|---|---|
| Prop c2rig, `2026-12-02-Q585-Sw-phibar.tex` l.398-416 (node Sw-JA-RIG) | C | complement only (beta = alpha^vee before/after one journey) | engine class M, a GIVEN mosaic |
| lem:forcing, `2026-11-14-Q585-G1-prop51.tex` l.109-118 | A | complement + uniqueness | given mosaic |
| lem:rigid, same file l.120-130 | A | complement (via forcing) | given mosaic |
| Lemma L1free, `2026-11-30-Q585-K1.tex` l.226-232 | A | complement + uniqueness (two runs end equal) | given mosaics |
| `2026-11-13-Q585-H1-migration-is-switching.tex` l.179 | A | uniqueness ("end state carries zero bits") | given mosaic |
| `2026-11-15-...-exchange.tex` l.173 (via lem:forcing) | A | complement | given mosaic |
| swap description, `2026-11-12-Q585-purbhoo-swap-vs-commutor.tex` l.54 | A | **EXISTENCE** of (empty, lambda, lambda^vee) | expository summary of Purbhoo Cor 3.4 |

Conclusion: every proof-chain consumer needs only "given a mosaic with one nest empty, the other two are complements
and the mosaic is the only one with that boundary". Existence is used only in the expository swap summary (11-12).
Today's tex proves complement + uniqueness for ALL mosaics (Purbhoo's, hence also class M, which is a subset of the
mosaics). Existence is COMPUTED: verify.py finds exactly one tiling per beta, all d, n<=8.
