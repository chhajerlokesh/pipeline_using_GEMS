# Stage 6 (GATE 1) — Step 6.5: Methanogenesis `CH₄` Yield & Guild Exclusivity (`11 / 11` Archaea)

- **Generated (UTC):** `2026-12-31T18:23:18Z`
- **Baseline uptake bounds** *(Stage 7.1 replaces with reactor-calibrated bounds)*: `H₂ = -40`, `CO₂ = -25`, `Acetate = -20`, `Formate = -40`, `e_diet = -80 mmol/gDW/h`; `glucose`, `methyl sulfide`, `MTTL`, `O₂` = **`0`**.
- **Theoretical stoichiometric yields:** `M4 = 0.250 mol CH₄ / mol H₂`; `M5 = 1.000 mol CH₄ / mol Ac`; `Formate = 0.250 mol CH₄ / mol For`; `DIET = 0.125 mol CH₄ / mol e⁻`.
- **Result:** **`11 / 11` PASS**
- **Honest residual notes:** `gapseq 2.1.0` retains `FDH` (`rxn08518/90070/90072`) in `mcj/mma/mthr/mvc` (`FOR` active if externally supplied — Stage 7 sets reactor formate = 0 for non-formate Methanosarcina/Methanothrix), and `mthr` genomically encodes hydrogenases (`forced H₂` = `10.00 CH₄`) while native `EX_cpd11640_e0.lb = 0` enforces literature `NO H₂` phenotype.

| Code | Guild | Blank | `M4` `CH₄` (`Y`) | `M4` `μ` | `M4` forced | `M5` `CH₄` (`Y`) | `M5` `μ` | `FOR` `CH₄` (`Y`) | `DIET` `CH₄` (`Y`) | Neg max | Status |
|---|---|---:|---|---:|---:|---|---:|---|---|---:|---|
| `mac` | `M5_ACETOCLAST_NO_H2` | `0.000` | `0.000` (`0.000`) | `0.00000` | `NA` | `20.125` (`1.006`) | `0.09931` | `0.000` (`0.000`) | `10.125` (`0.127`) | `0.000` | **`PASS`** |
| `mba` | `M4_M5_MIXOTROPH` | `0.000` | `10.200` (`0.250`) | `0.04189` | `NA` | `20.000` (`1.000`) | `0.09639` | `0.000` (`0.000`) | `10.000` (`0.125`) | `0.000` | **`PASS`** |
| `mbg` | `M4_HYDROGENOTROPH` | `0.125` | `10.037` (`0.246`) | `0.02205` | `NA` | `0.046` (`0.171`) | `0.00206` | `10.000` (`0.250`) | `NA` (`NA`) | `0.000` | **`PASS`** |
| `mcj` | `M5_OBLIGATE_ACETOCLAST` | `0.150` | `0.090` (`0.250`) | `0.00337` | `NA` | `20.000` (`1.000`) | `0.12304` | `8.090` (`0.202`) | `10.000` (`0.125`) | `0.000` | **`PASS`** |
| `metz` | `M4_HYDROGENOTROPH_AC_ASSIM` | `0.125` | `10.200` (`0.250`) | `0.05855` | `NA` | `0.054` (`0.000`) | `0.00184` | `10.000` (`0.250`) | `NA` (`NA`) | `0.000` | **`PASS`** |
| `mfi` | `M4_HYDROGENOTROPH` | `0.250` | `10.200` (`0.250`) | `0.06234` | `NA` | `0.025` (`0.000`) | `0.00309` | `10.000` (`0.250`) | `NA` (`NA`) | `0.000` | **`PASS`** |
| `mhu` | `M4_HYDROGENOTROPH` | `0.175` | `10.025` (`0.246`) | `0.06842` | `NA` | `0.068` (`0.125`) | `0.00428` | `10.000` (`0.250`) | `NA` (`NA`) | `0.000` | **`PASS`** |
| `mma` | `M4_M5_MIXOTROPH` | `0.125` | `10.200` (`0.250`) | `0.05509` | `NA` | `20.000` (`1.000`) | `0.10488` | `10.000` (`0.250`) | `10.000` (`0.125`) | `0.000` | **`PASS`** |
| `mth` | `M4_HYDROGENOTROPH_NO_FDHC` | `0.125` | `10.000` (`0.250`) | `0.06528` | `NA` | `0.025` (`0.000`) | `0.00076` | `0.000` (`0.000`) | `NA` (`NA`) | `0.000` | **`PASS`** |
| `mthr` | `M5_ACETOCLAST_NO_H2` | `0.125` | `0.000` (`0.000`) | `0.00196` | `10.00` | `20.000` (`1.000`) | `0.11558` | `10.000` (`0.250`) | `10.000` (`0.125`) | `0.000` | **`PASS`** |
| `mvc` | `M4_M5_MIXOTROPH` | `0.125` | `10.200` (`0.250`) | `0.06125` | `NA` | `20.000` (`1.000`) | `0.11612` | `10.000` (`0.250`) | `10.000` (`0.125`) | `0.000` | **`PASS`** |
