# Stage 9 — Step 9.1: Gated Candidate Consortia (`2,659` Frozen Universe + Locked Config)

- **Generated (UTC):** `2027-01-01T05:23:59Z`
- **Source:** Stage `4.7` `step07_candidate_consortia.tsv` (**`2,659`** = `2,652` Pool A + `7` Pool B; `742` strict `KEEP`-only; `0` `mmp+mcj` clashes).
- **Locked Stage 9 abundance floor:** **`X_min = 0.05`** (`5%` per member) — resolves `config/pipeline_config.json` `TBD_before_stage_9`.
- **Locked thermodynamic operating box (Stage `8.6B`):** Pool A (`35 °C`) **`pH₂ = 2.0 Pa`** (`[0.39, 4.85]`), **`[For] = 1.0 µM`** (`≤ 3.99`); Pool B (`55 °C`) **`pH₂ = 10.0 Pa`** (`[1.90, 14.41]` van 't Hoff) — **`28/28` exchanges `ΔG′ < 0`**.
- **Locked nominal feed (`67 mmol e⁻/gDW/h`):** `Prop = -1.5`, `But = -1.0`, `EtOH = -1.5`, `Ac = -1.0 mmol/gDW/h`; `DIET` nominal `e_diet = 80.0 mmol e⁻/gDW/h` (swept `0–80` in Step `9.4`).

## Eligibility Summary
| Metric | Count |
|---|---:|
| Total frozen Stage `4.7` consortia | **`2659`** |
| Pool A `MIET_eligible` (`≥1` Stage `8.6` `MIET`/`BOTH` edge) | **`2645`** |
| Pool B `MIET_eligible` (`55 °C`, `pth` MIET-only) | **`7`** |
| Pool A `DIET_all_members_wired` + feasible pair (pure `DIET`!) | **`423`** |
| Pool A `DIET_has_feasible_pair` (incl. mixed wired+non-wired) | **`1664`** |
| Pool B `DIET_all_members_wired` | **`0`** (`pth` not DIET-wired) |
| Cut (no feasible Stage `8.6` pair in either mode) | **`7`** |
| Tagged PDF positive controls (p. 17) | **`4` / 4** |

## Breakdown by Consortium Size
| Size | `MIET_eligible` | `DIET_all_wired & pair` | `DIET_has_pair` |
|---:|---:|---:|---:|
| 2 | 48 | 12 | 12 |
| 3 | 288 | 66 | 114 |
| 4 | 916 | 160 | 496 |
| 5 | 1400 | 185 | 1042 |

## Tagged PDF Positive Controls (p. 17)
| Tag | Consortium ID | Pool | Members | `MIP` | `MRO` | Stage `8.6` Verdict |
|---|---|---|---|---:|---:|---|
| `POS_CTRL_GME_MBA_DIET` | `Pool_A_K2_00010` | `Pool_A` | `gme,mba` | `3.000` | `0.2609` | **`BOTH`** |
| `POS_CTRL_SFU_MHU_MIET` | `Pool_A_K2_00038` | `Pool_A` | `mhu,sfu` | `5.000` | `0.2609` | **`MIET-only`** |
| `POS_CTRL_SWO_MHU_MIET` | `Pool_A_K2_00046` | `Pool_A` | `mhu,swo` | `2.000` | `0.3200` | **`MIET-only`** |
| `POS_CTRL_PTH_MTH_MIET` | `Pool_B_K2_00002` | `Pool_B` | `mth,pth` | `4.000` | `0.3750` | **`MIET-only`** |
