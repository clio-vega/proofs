# LEAN 2026-12-05 c1 — RIG-forcing Lemma counts: shoelace + per-tile areas

**Target.** Lemma `lem:area` ("counts") of `proofs/2026-12-04-Q585-RIG-forcing.tex` (l.87–94), with the
shoelace hypothesis `hH` and the tile-area constants discharged.
**Project.** `projects/lean/tworow_d4_kernel`, file `TworowD4Kernel/Q585RigCounts.lean`
(imports `Q585RigLattice`), local commit **2ab324a** (PAT dead; not pushed). `lake build` green, 3547 jobs.
**Sorries: 0.** No `native_decide`.

## What builds sorry-free
| Declaration | Statement |
|---|---|
| `Hpaper d m`, `Hccw d m` | the six vertices as ℤ⁴ vectors: A=(0,0,0,0), A'=(d,0,0,0), B'=(0,0,−m,m), B=(0,d,−m,m), C'=(0,d,0,m), C=(d,0,0,m) |
| `H_vertices` | these are exactly the paper's constructions l.41–42 from the `U` table (A'=d·U0, B'=m·U5, B=B'+d·U2, C'=B+m·U1, C=C'+d·U10), and C = d·U0 + m·U3 |
| `Hccw_reverse` | Hccw = (Hpaper.reverse).rotate 4 |
| `shoelace_H` | shoelace in the **paper's order A'AB'BC'C** = **−**((√3/4)(d²+m²) + (3/2)dm): that order is **clockwise** |
| `shoelace_Hccw` | ccw order A A' C C' B B': = (√3/4)(d²+m²) + (3/2)dm, all naturals d, m (= old `hH`) |
| `shoelace_lesion_swap` | swapping adjacent A, A' at d=m=1 gives √3/2 + 3/4 ≠ √3/2 + 3/2 (non-void lesion) |
| `triArea_eq` | every unit triangle {u_{30k}, u_{30(k+2)}}, all k (reduced mod 12), has area ½·|det| = √3/4 |
| `parArea_pairs`, `parArea_survivor` | the five α=∅ types: squares (0,3),(2,5),(1,4) area 1; rhombi (1,2),(3,4) area ½ |
| `sum_triArea`, `sum_parArea` | list sums of the tile areas |
| `counts'` | tiling recorded as triangle list T and parallelogram-type list P ⊆ survivors; **only hypothesis `area_additivity`**: shoelace(Hccw) = Σ triArea + Σ parArea. Conclusion: #T = d²+m² and 2·#sq + #rh = 3dm |

## Still a hypothesis / not covered
* `area_additivity` (measure additivity over a tiling) — by design, not formalised.
* That T, P come from an actual mosaic of H (vertices in π(ℤ⁴) via 1-skeleton connectivity; stretch target 4).
  Not attempted; no statement sketch committed.
* The split N₀ / N₁ of triangles is not tracked in `counts'` (it gives N₀+N₁ = #T, which is what the paper uses).

## Observation (paper wording)
The paper's vertex order A'AB'BC'C is clockwise, so a literal shoelace on it gives −area. Harmless
(area is |·|), but `shoelace_H` records the sign.

## `#print axioms`
```
'Q585RigLattice.counts'' depends on axioms: [propext, Classical.choice, Quot.sound]
'Q585RigLattice.shoelace_Hccw' depends on axioms: [propext, Classical.choice, Quot.sound]
'Q585RigLattice.shoelace_H' depends on axioms: [propext, Classical.choice, Quot.sound]
'Q585RigLattice.shoelace_lesion_swap' depends on axioms: [propext, Classical.choice, Quot.sound]
'Q585RigLattice.triArea_eq' depends on axioms: [propext, Classical.choice, Quot.sound]
'Q585RigLattice.parArea_survivor' depends on axioms: [propext, Classical.choice, Quot.sound]
'Q585RigLattice.H_vertices' depends on axioms: [propext, Classical.choice, Quot.sound]
'Q585RigLattice.Hccw_reverse' depends on axioms: [propext, Quot.sound]
```

## Registry
`Sw-JA-RIG-forcing-lattice-kernel` (stays lean-verified): `lean` field extended with the new names; approach
records `area_additivity` as the sole remaining hypothesis. Parent `Sw-JA-RIG-forcing-inhouse` untouched (proved).
`registry_validate.py`: OK. trustcheck validate `--files-dir .`: 0 problem lines, last line `OK: ... is valid`.
oom_kill 127 before and after every build.
