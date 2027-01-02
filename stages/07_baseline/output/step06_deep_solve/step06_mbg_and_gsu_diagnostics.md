# Stage 7 — Step 7.6D: `mbg` Paired Auxotrophy & `gsu` Fumarate-Fermentation Diagnostics

- **Generated (UTC):** `2026-12-31T19:39:15Z`
## 1. `mbg` (`Methanoculleus bourgensis`): `0` Single `AUX` yet `μ_prototroph = 0.00000`
- **Exact synthetic-lethal pair identified:** **`(Glycine, L-Serine) → μ = 0.00000`**.
- Either `Glycine` alone (`μ = 0.0161`) OR `L-Serine` alone (`μ = 0.0161`) rescues growth from all-zero (`GlyA` interconverts `Gly ⇔ Ser`).
- `ALL-VITS-ONLY` = `0.00000`; `ALL-AAs-ONLY` = `0.22122`.

## 2. `gsu` (`Geobacter sulfurreducens` PCA, `gapseq 2.1.0`): Fumarate Fermentation Artifact
- `FUM_SOLO` (`fum = -14, Ac = 0`) yields **`μ = 0.26866`**, **`CO₂ = +26.35`**, **`H₂ = +22.77`**, **`Acetate = +11.22`**.
- **Root cause:** two empty-GPR `gapseq` auto-gapfills — **`rxn05938_c0` (`PFOR`, `gpr=''`, `-11.93`)** and **`rxn90057_c0` (`ferredoxin hydrogenase / Ech`, `gpr=''`, `+11.92`)** — ferment fumarate to `Ac + CO₂ + H₂` without enforcing `ΔG′ < 0`.
- **Mitigation:** `EX_cpd00106_e0 = 0` in ALL Stage 8–11 AD cocultures (`gsu` runs on `acetate + DIET` only!).
