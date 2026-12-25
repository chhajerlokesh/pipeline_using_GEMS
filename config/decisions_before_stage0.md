# Decisions to Settle Before Downstream Stages (PDF p. 21)

Edit [pipeline_config.json](file:///Users/lokeshchhajer/Documents/Pipeline_using_GEMS/config/pipeline_config.json) once confirmed. Current values reflect the PDF defaults.

| # | Decision | Current value | Status | Impacts |
|---|---|---|---|---|
| 1 | Target reactor: mesophilic (Pool A, 35 °C / 308 K), thermophilic (Pool B, 55 °C / 328 K), or both | `both_pools_defined_TBD` | Pending | Stage 4 |
| 2 | Which strains can be sourced (culture collection) and their biosafety level | `TBD_after_culture_collection_check` | Pending | Stages 3, 12 |
| 3 | Definition of "grows" and CCI weights (`w_C, w_G, w_T, w_S, w_R`) | Equal `0.2` each | PDF default | Stage 9 |
| 4 | Maximum consortium size (and max oxidisers / methanogens) | `2–5` (max 3 oxidisers, max 3 methanogens) | PDF default | Stages 4, 9 |
| 5 | Representative donor substrate mixture (propionate : butyrate : ethanol : acetate) | Ratios `TBD` | Pending | Stages 7, 9, 11 |
| 6 | Whether optional aerobic Pool C compartment is in scope | `false` (negative controls & optional QS) | PDF default | Stages 4, 11 |

## Key Recorded Thresholds
- **Partial-carrier cutoff:** `0.67` (`0.67 ≤ s < 1` kept, flagged, **never rounded up**; `M6a` `2/3 = 0.6667` edge case noted for Stage 2.8)
- **Genome QC (Stage 1):** CheckM2 completeness `>90%`, contamination `<5%`, FastANI `>95%`
- **Reactor defaults (Stages 4, 8):** pH `~7.0`; Pool A `35 °C` (`308 K`); Pool B `55 °C` (`328 K`)
- **Structure confidence (Stage 10):** pLDDT `<70` unreliable (do not interpret local geometry)
- **Rank stability (Stage 9):** median Kendall's τ `≥ 0.6`
