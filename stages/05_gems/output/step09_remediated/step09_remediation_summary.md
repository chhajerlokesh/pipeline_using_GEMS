# Stage 5 — Step 5.9: Remediated `18 / 18` GEMs (All 6 Problems Fixed)

- **Generated (UTC):** `2026-12-31T12:40:52Z`
- **Pre-remediation snapshot preserved untouched in:** `stages/05_gems/output/step08_final_models/`
- **Namespaces (down from 3 to 2!):** `{'ModelSEED': 14, 'BiGG': 4}` (zero `KEGG`-only models!)
- **ATP loops (`ATPM_closed == 0`):** **`18 / 18`** (both Hamilton 2015 loops eliminated!)
- **`libsbml` strict consistency (`sev ≥ 2` errors == 0):** **`18 / 18`**
- **`DIET` stored `Δcharge == 0.0`:** **`11 / 11`** (`0` new ATP loops!)
- **Non-zero biomass:** **`18 / 18`**
- **Archaea `M4`/`M5` curation:** **`11 / 11` balanced `MCR` + `HDR`**, **`11 / 11` `5/5` cofactors** (incl. `mac` `H₄SPT`), **`11 / 11` guild tests PASS**

## 1. Swap Benchmark (`4` Swapped to `gapseq 2.1.0`)

| Code | Previous Model | Prev Cbal | Prev `ATPM` | Prev SBML Err | `gapseq` Cbal | `gapseq` `ATPM` | `gapseq` Err | Reason |
|---|---|---:|---:|---|---:|---:|---|---|
| `mhu` | `Published_iMhu428_Hamilton2015` | `97.2%` | `1000.0` | `1 (id=10307:Duplicate 'metaid' attribute value)` | **`100.0%`** | **`0.0`** | **`0 (CLEAN)`** | P1: iMhu428 83.5% rev, nested ATP loops=1000, empty metaid -> gapseq 2.1.0 100% Cbal/Mbal, 0 loops, 0 SBML errors |
| `sfu` | `Published_iSfu648_Hamilton2015` | `100.0%` | `1000.0` | `2 (id=2020303:Chemical formula must be string; id=2020303:Chemical formula must be string)` | **`100.0%`** | **`0.0`** | **`0 (CLEAN)`** | P1: iSfu648 84.9% rev, nested ATP loops=1000, bad formula='none', lone KEGG NS -> gapseq 2.1.0 100% Cbal/Mbal, 0 loops |
| `gsu` | `CarveMe_gramneg` | `81.5%` | `0.0` | `0 (CLEAN)` | **`100.0%`** | **`0.0`** | **`0 (CLEAN)`** | P2: CarveMe 81.5% Cbal (250 charge-imbalanced rxns) -> gapseq 2.1.0 100.0% Cbal/Mbal, 0 ATP loops, ModelSEED |
| `sat` | `CarveMe_gramneg` | `80.5%` | `0.0` | `0 (CLEAN)` | **`100.0%`** | **`0.0`** | **`0 (CLEAN)`** | P2: CarveMe 80.5% Cbal (271 charge-imbalanced rxns) -> gapseq 2.1.0 100.0% Cbal/Mbal, 0 ATP loops, ModelSEED |

## 2. Final `18 / 18` Remediated Model Table

| Code | Source | NS | Err | Mbal% | Cbal% | `ATPM` (OFF) | DIET `ΔQ` | `μ` (h⁻¹) | Medium |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
| `dpr` | `gapseq_2.1.0` | `ModelSEED` | `0` | `100.0%` | `100.0%` | `0.0000` | `+0.0` | `0.14610` | `default_anaerobic` |
| `gme` | `Published_iAF987_BiGG` | `BiGG` | `0` | `99.9%` | `99.8%` | `0.0000` | `+0.0` | `0.04732` | `default_anaerobic` |
| `gsu` | `gapseq_2.1.0_remediated` | `ModelSEED` | `0` | `100.0%` | `100.0%` | `0.0000` | `+0.0` | `0.09084` | `default_anaerobic` |
| `mac` | `Published_iMB745_opencobra` | `BiGG` | `0` | `86.8%` | `93.0%` | `0.0000` | `+0.0` | `0.09326` | `default_anaerobic` |
| `mba` | `Published_iMG746_PhysiCelldFBA` | `BiGG` | `0` | `100.0%` | `92.8%` | `0.0000` | `+0.0` | `0.02076` | `default_anaerobic` |
| `mbg` | `gapseq_2.1.0` | `ModelSEED` | `0` | `100.0%` | `100.0%` | `0.0000` | `NA` | `0.07042` | `default_anaerobic` |
| `mcj` | `gapseq_2.1.0` | `ModelSEED` | `0` | `100.0%` | `100.0%` | `0.0000` | `+0.0` | `0.07092` | `default_anaerobic` |
| `metz` | `gapseq_2.1.0` | `ModelSEED` | `0` | `100.0%` | `100.0%` | `0.0000` | `NA` | `0.05855` | `default_anaerobic` |
| `mfi` | `gapseq_2.1.0` | `ModelSEED` | `0` | `100.0%` | `100.0%` | `0.0000` | `NA` | `0.17244` | `default_anaerobic` |
| `mhu` | `gapseq_2.1.0_remediated` | `ModelSEED` | `0` | `100.0%` | `100.0%` | `0.0000` | `NA` | `0.07040` | `default_anaerobic` |
| `mma` | `gapseq_2.1.0` | `ModelSEED` | `0` | `99.8%` | `100.0%` | `0.0000` | `+0.0` | `0.11217` | `default_anaerobic` |
| `mth` | `Published_iMTD22IC_BioModels` | `BiGG` | `0` | `98.9%` | `99.3%` | `0.0000` | `NA` | `0.07708` | `default_anaerobic` |
| `mthr` | `gapseq_2.1.0` | `ModelSEED` | `0` | `99.8%` | `100.0%` | `0.0000` | `+0.0` | `0.12876` | `default_anaerobic` |
| `mvc` | `gapseq_2.1.0` | `ModelSEED` | `0` | `99.8%` | `100.0%` | `0.0000` | `+0.0` | `0.22329` | `default_anaerobic` |
| `pth` | `gapseq_2.1.0` | `ModelSEED` | `0` | `100.0%` | `100.0%` | `0.0000` | `NA` | `0.18143` | `default_anaerobic` |
| `sat` | `gapseq_2.1.0_remediated` | `ModelSEED` | `0` | `100.0%` | `100.0%` | `0.0000` | `+0.0` | `0.17060` | `default_anaerobic` |
| `sfu` | `gapseq_2.1.0_remediated` | `ModelSEED` | `0` | `100.0%` | `100.0%` | `0.0000` | `+0.0` | `0.18816` | `default_anaerobic` |
| `swo` | `gapseq_2.1.0` | `ModelSEED` | `0` | `100.0%` | `100.0%` | `0.0000` | `NA` | `0.08886` | `default_anaerobic` |

## 3. Archaea Guild Retest (`11 / 11`, Strict Anaerobic — Zero `O₂`/`CO`/`CH₄`/`biomass` Uptake)

| Code | Guild | `MCR` | `HDR` | Cof | Blank | `M4` `CH4` (net) | `M5` `CH4` (net) | Status |
|---|---|---|---|---|---:|---|---|---|
| `mac` | `M5_ACETOCLAST_NO_H2` | `BALANCED` | `YES` | **`5/5`** | `0.000` | `0.000` (`0.000`) | `20.000` (`20.000`) | **`PASS_PURE_M5_NO_H2`** |
| `mba` | `M4_M5_MIXOTROPH` | `BALANCED` | `YES` | **`5/5`** | `0.000` | `10.500` (`10.500`) | `20.000` (`20.000`) | **`PASS_MIXOTROPH`** |
| `mbg` | `M4_HYDROGENOTROPH` | `BALANCED` | `YES` | **`5/5`** | `0.125` | `10.125` (`10.000`) | `0.171` (`0.046`) | **`PASS_PURE_M4`** |
| `mcj` | `M5_OBLIGATE_ACETOCLAST` | `BALANCED` | `YES` | **`5/5`** | `0.150` | `0.240` (`0.090`) | `20.150` (`20.000`) | **`PASS_M5_DOMINANT`** |
| `metz` | `M4_HYDROGENOTROPH_AC_ASSIM` | `BALANCED` | `YES` | **`5/5`** | `0.125` | `10.625` (`10.500`) | `0.179` (`0.054`) | **`PASS_PURE_M4`** |
| `mfi` | `M4_HYDROGENOTROPH` | `BALANCED` | `YES` | **`5/5`** | `0.250` | `10.250` (`10.000`) | `0.275` (`0.025`) | **`PASS_PURE_M4`** |
| `mhu` | `M4_HYDROGENOTROPH` | `BALANCED` | `YES` | **`5/5`** | `0.175` | `10.175` (`10.000`) | `0.243` (`0.068`) | **`PASS_PURE_M4`** |
| `mma` | `M4_M5_MIXOTROPH` | `BALANCED` | `YES` | **`5/5`** | `0.500` | `18.125` (`17.625`) | `27.625` (`27.125`) | **`PASS_MIXOTROPH`** |
| `mth` | `M4_HYDROGENOTROPH_NO_FDHC` | `BALANCED` | `YES` | **`5/5`** | `0.625` | `10.625` (`10.000`) | `0.750` (`0.125`) | **`PASS_PURE_M4`** |
| `mthr` | `M5_ACETOCLAST_NO_H2` | `BALANCED` | `YES` | **`5/5`** | `0.125` | `0.125` (`0.000`) | `20.125` (`20.000`) | **`PASS_PURE_M5_NO_H2`** |
| `mvc` | `M4_M5_MIXOTROPH` | `BALANCED` | `YES` | **`5/5`** | `0.500` | `18.125` (`17.625`) | `27.625` (`27.125`) | **`PASS_MIXOTROPH`** |
