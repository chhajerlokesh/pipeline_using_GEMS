# Decisions Locked / Executed Across Stages 0–9 (PDF p. 21)

Updated `2027-01-01` to match actual executed settings in [pipeline_config.json](file:///Users/lokeshchhajer/Documents/Pipeline_using_GEMS/config/pipeline_config.json). Full chronological log: [decision_log.md](file:///Users/lokeshchhajer/Documents/Pipeline_using_GEMS/config/decision_log.md).

| # | Decision | Executed value | Sign-off status | Impacts |
|---|---|---|---|---|
| 1 | Target reactor: mesophilic (Pool A, 35 °C / 308.15 K), thermophilic (Pool B, 55 °C / 328.15 K), or both | **Both** (`14` Pool A + `4` Pool B active strains) | `executed_default_pending_user_signoff` | Stages 4, 7–9, 11 |
| 2 | Strain sourcing (culture collection) & biosafety level | 109-DOI literature BSL (`18` active BSL-1; `pae`/`smar` BSL-2 vetoed) + Step `3.2` VFDB only (`3.1, 3.3–3.8` skipped; no Stage 3 changes per user) | `partial_pending_external_certs_and_skipped_stage3` | Stages 3, 4, 12 |
| 3 | Definition of "grows" and CCI weights (`w_C, w_G, w_T, w_S, w_R`) | `μ* ≥ 0.0005 h⁻¹` (Stage 9) / `0.001 h⁻¹` (Stage 8.6); equal `0.2` each + `20`-weight grid + `CCI_adj` (`0/-0.05/-0.10`/flag) | `executed_default_pending_user_signoff` | Stages 8, 9 |
| 4 | Maximum consortium size (and max oxidisers / methanogens) | `2–5` (max `3` oxidisers, max `3` methanogens → `2,659` v2 consortia) | `executed_default_pending_user_signoff` | Stages 4, 9 |
| 5 | Representative donor substrate mixture (`Prop : But : EtOH : Ac`) | Nominal `-1.5 : -1.0 : -1.5 : -1.0 mmol/gDW/h` (`67 e⁻`) + `prop_rich`, `etoh_rich`, `vfa_shock` sweeps | `executed_default_pending_user_signoff` | Stages 7, 9, 11 |
| 6 | Optional aerobic Pool C compartment in scope? | **`false`** (hard-veto & negative controls only) | `executed_default_pending_user_signoff` | Stages 4, 9, 11 |

## Key Locked Thresholds & Solver Policy
- **Partial-carrier cutoff:** `0.67` (`0.67 ≤ s < 1` kept, flagged, **never rounded up**; `0` strains hit `M6a` `2/3 = 0.6667`)
- **Genome QC (Stage 1):** CheckM2 completeness `>90%`, contamination `<5%`, FastANI `>95%`
- **Stage 3.2 DIAMOND strict/relaxed (VFDB only):** `≥80/80/80` / `≥60/60/60` (`%id / qcov / scov`); `3.1, 3.3–3.8` skipped (no Stage 3 changes per user)
- **Reactor defaults (Stages 4, 8):** pH `7.0`; Pool A `35 °C` (`308.15 K`, `pH₂ ∈ [0.39, 4.85] Pa`, `[For] ≤ 3.99 µM`); Pool B `55 °C` (`328.15 K`)
- **Stage 9 abundance floor & `AA/Vit` trace cap:** `X_min = 0.05` (`5%`), nominal `AA/Vit = -0.05` / tightened `T2`-clean **`-0.005 mmol/gDW/h`**
- **Stage 9 LP solver policy (Step 9.11+):** `GLPK`, `presolve=True`, `timeout=30 s`, primal `X_i` bound tol `1e-4`, `|ΣX_i−1| ≤ 1e-3`, `e_diet` bal tol `1e-4`, seed `42`
- **Structure confidence (Stage 10):** pLDDT `<70` unreliable (do not interpret local geometry)
- **Rank stability (Stage 9):** median Kendall's τ `≥ 0.60`
