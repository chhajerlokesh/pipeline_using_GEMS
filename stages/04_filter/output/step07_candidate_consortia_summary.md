# Stage 4 — Step 4.7: Frozen Candidate Consortium List Summary (v2 — 109-DOI Verified)

- **Generated (UTC):** `2026-12-31T07:37:07Z`
- **Previous v1 snapshot preserved in:** `stages/04_filter/output/v1_pre_109doi/` (`7,171` consortia)
- **Rules (`config/pipeline_config.json`):** size `2–5`, `≥1` oxidiser + `≥1` methanogen, max `3` oxidisers / `3` methanogens, **one pool per consortium**.
- **109-DOI exclusions applied in v2:** removed `ckl` (chain elongator veto), `dsy` (off-target dechlorinator), `mmp` (marine salinity), alongside earlier `rfr` (`Tmax<35 °C`/no DIET) and `son` (Pool C negative control).
- **`M5` coverage rule:** counts **catabolic `M5` only** (`mac`, `mba`, `mcj`, `mma`, `mthr`, `mvc`).

## Counts by Pool and Size (v2)

| Pool | Ox × Meth | Size 2 | Size 3 | Size 4 | Size 5 | **Total** | Full `M1–M5` (`5/5`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`Pool_A` (`35 °C`, KEEP+CAUTION+HOLD)** | `6 × 8` | `48` | `288` | `916` | `1400` | **`2652`** | `1073` |
| **`Pool_B` (`55 °C`)** | `1 × 3` | `3` | `3` | `1` | `0` | **`7`** | `0` |
| **Combined v2 frozen list** | — | `51` | `291` | `917` | `1400` | **`2659`** | `1073` |

## Strict `KEEP`-Only & Reference Sensitivity Counts

- **Strict `Pool_A` `KEEP`-only (`4 ox: gme, gsu, sfu, swo` × `7 meth: mac, mba, mbg, mcj, mfi, mhu, mma`):** **`742`** consortia (`191` with full `M1–M5 = 5/5`).
- **Plan B (`Pool_A`, published archaeal GEMs now `mac, mba` only — `mmp` excluded):** **`123`** consortia.
- **`SALINITY_CLASH_mmp_mcj`:** **`0`** (eliminated by excluding marine `mmp`! Was `344` in v1.)
- **`SALINITY_CHECK_mac_2to4gL_vs_mcj`:** **`167`** consortia *(non-blocking: 2–4 g/L NaCl DIET stimulation window bridges `mac` vs freshwater `mcj`; see `bioaugmentation_diet_params.tsv`).*
- **PDF math cross-checks:** `Pool_B == 7` **PASS**; raw `10×9 == 12,495` **PASS**.
- **Reduction vs. Stage 4 v1:** **`7,171 → 2,659`** (**`-4,512`**, **`-62.9%`** cleaner search space!).
