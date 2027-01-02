# Stage 9 — Step 9.9: `GATE 2` Formal Membership Decision (PDF p. 18)

- **Generated (UTC):** `2027-01-01T06:54:23Z` | **Stop-check C status:** **`STOP_CHECK_C_FAIL_STRICT_T1`** | **Gate-2 Verdict:** **`CONDITIONAL_HOLD_PENDING_T1_AND_SAFETY`** *(Stage 3 `INCOMPLETE` — `3.2 VFDB` only; strict `T1` `0/4 FAIL`!)*
- **Step 9.11 addendum:** Recovering `dpr,gme,mma,sfu` (`CH₄=6.5891`) lifts **`Pool_A_K5_02154`** (`dpr,gme,mac,mma,sfu` `DIET`) from `R=0.7037, CCI=0.8697` to **`R=0.9037, CCI=0.9097`** (`0` SPOF, virtual `#1` tie with `01536` `0.9094`; see [step11_loo_corrected_cci.tsv](../step11_repaired/step11_loo_corrected_cci.tsv)).
- **Gate-2 pass rules checked per member:** (1) capability (`M1–M6b`), (2) pool/pH/salinity compatibility, (3) `BSL-1` + `VFDB strict = 0`, (4) `ΔG′ < 0` in operating box, (5) positive LOO `Δ_i` OR redundancy gain (`G/S/R`).
- **Note:** Design candidates are *preliminary in-silico specifications, pending experimental calibration* (Stage `12` bench falsification tests!).

### `Pool_A_DIET_TOP1_CCI` — `Pool_A_K5_01536` (`Pool_A`, `DIET`, **`gme,mcj,mma,mvc,sfu`**)
- **Metrics:** `CCI = 0.9094` (`C=0.9987, G=0.6800, T=1.0000, S=0.9750, R=0.8931`) · `μ* = 0.11160 h⁻¹` · `CH₄ (0.95×μ*) = 0.7270 – 6.9588` · `M1–M5 = 5/5` · `strict_KEEP = NO`
- **Flags:** `HOLD_mvc_MISSING_KINETICS` · **SPOFs:** `gme`

| Member | Modules | Pool/BSL/VFDB | `ΔG′<0` | `X_i` Window (`0.95×μ*`) | `Δμ_i` / `ΔCH₄_i` | Lost Mods | Decision |
|---|---|---|---|---|---|---|---|
| `gme` | `M2,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `0.0978 – 0.6055` | `+0.07564` / `+3.5101` | `none` | **`KEEP`** |
| `mcj` | `M4,M5,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `0.0500 – 0.7294` | `+0.00000` / `+0.1053` | `none` | **`KEEP`** |
| `mma` | `M3,M4,M5,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `0.0500 – 0.4753` | `+0.00000` / `-0.0053` | `none` | **`KEEP`** |
| `mvc` | `M3,M4,M5,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `0.0500 – 0.7270` | `+0.00000` / `-0.0119` | `none` | **`KEEP_WITH_FLAG`** |
| `sfu` | `M1,M2,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `0.0500 – 0.1436` | `+0.00000` / `+0.0440` | `M1` | **`KEEP`** |

- **Consortium Gate-2 Status:** **`CONDITIONAL_PASS_PENDING_T1_AND_STAGE3`**

### `Pool_A_DIET_TOP1_STRICT_KEEP` — `Pool_A_K3_00615` (`Pool_A`, `DIET`, **`gme,mma,sfu`**)
- **Metrics:** `CCI = 0.8350` (`C=1.0000, G=0.6664, T=1.0000, S=0.9800, R=0.5284`) · `μ* = 0.11160 h⁻¹` · `CH₄ (0.95×μ*) = 6.5948` · `M1–M5 = 5/5` · `strict_KEEP = YES`
- **Flags:** `none` · **SPOFs:** `mma`

| Member | Modules | Pool/BSL/VFDB | `ΔG′<0` | `X_i` Window (`0.95×μ*`) | `Δμ_i` / `ΔCH₄_i` | Lost Mods | Decision |
|---|---|---|---|---|---|---|---|
| `gme` | `M2,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `see core51` | `+0.08046` / `+2.7357` | `none` | **`KEEP`** |
| `mma` | `M3,M4,M5,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `see core51` | `+0.09970` / `+6.5948` | `M3,M4,M5` | **`KEEP`** |
| `sfu` | `M1,M2,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `see core51` | `+0.01154` / `-0.1545` | `M1` | **`KEEP`** |

- **Consortium Gate-2 Status:** **`CONDITIONAL_PASS_PENDING_T1_AND_STAGE3`**

### `Pool_A_MIET_TOP1_CCI` — `Pool_A_K5_01147` (`Pool_A`, `MIET`, **`dpr,gme,mfi,mma,mvc`**)
- **Metrics:** `CCI = 0.8688` (`C=1.0000, G=0.8510, T=0.6501, S=0.9350, R=0.9079`) · `μ* = 0.11160 h⁻¹` · `CH₄ (0.95×μ*) = 5.3389 – 6.8001` · `M1–M5 = 5/5` · `strict_KEEP = NO`
- **Flags:** `CAUTION_dpr_SRB_NO_SULFATE;HOLD_mvc_MISSING_KINETICS` · **SPOFs:** `none`

| Member | Modules | Pool/BSL/VFDB | `ΔG′<0` | `X_i` Window (`0.95×μ*`) | `Δμ_i` / `ΔCH₄_i` | Lost Mods | Decision |
|---|---|---|---|---|---|---|---|
| `dpr` | `M1,M2` | `Pool_A/BSL-1/VF=0` | `YES` | `0.0500 – 0.1009` | `+0.03409` / `+1.5160` | `M1` | **`KEEP_WITH_FLAG`** |
| `gme` | `M2,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `0.0661 – 0.0931` | `+0.04983` / `+1.4468` | `none` | **`KEEP`** |
| `mfi` | `M4,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `0.4076 – 0.7792` | `+0.03736` / `-0.7831` | `none` | **`KEEP`** |
| `mma` | `M3,M4,M5,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `0.0500 – 0.3755` | `+0.00000` / `+0.1042` | `none` | **`KEEP`** |
| `mvc` | `M3,M4,M5,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `0.0500 – 0.3710` | `+0.00000` / `-0.0153` | `none` | **`KEEP_WITH_FLAG`** |

- **Consortium Gate-2 Status:** **`CONDITIONAL_PASS_PENDING_T1_AND_STAGE3`**

### `Pool_A_MIET_TOP1_STRICT_KEEP` — `Pool_A_K5_01532` (`Pool_A`, `MIET`, **`gme,mcj,mfi,mma,sfu`**)
- **Metrics:** `CCI = 0.8586` (`C=0.9462, G=0.8541, T=0.6501, S=0.9350, R=0.9078`) · `μ* = 0.11160 h⁻¹` · `CH₄ (0.95×μ*) = 5.0289 – 6.8652` · `M1–M5 = 5/5` · `strict_KEEP = YES`
- **Flags:** `none` · **SPOFs:** `none`

| Member | Modules | Pool/BSL/VFDB | `ΔG′<0` | `X_i` Window (`0.95×μ*`) | `Δμ_i` / `ΔCH₄_i` | Lost Mods | Decision |
|---|---|---|---|---|---|---|---|
| `gme` | `M2,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `0.0591 – 0.0960` | `+0.04681` / `+1.4133` | `none` | **`KEEP`** |
| `mcj` | `M4,M5,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `0.0500 – 0.4053` | `+0.00000` / `+0.0359` | `none` | **`KEEP`** |
| `mfi` | `M4,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `0.3647 – 0.7802` | `+0.03409` / `-0.8061` | `none` | **`KEEP`** |
| `mma` | `M3,M4,M5,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `0.0500 – 0.3804` | `-0.00253` / `+0.0639` | `M3` | **`KEEP`** |
| `sfu` | `M1,M2,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `0.0500 – 0.1209` | `+0.03200` / `+1.5850` | `M1` | **`KEEP`** |

- **Consortium Gate-2 Status:** **`CONDITIONAL_PASS_PENDING_T1_AND_STAGE3`**

### `Pool_B_MIET_TOP1_CCI` — `Pool_B_K4_00007` (`Pool_B`, `MIET`, **`metz,mth,mthr,pth`**)
- **Metrics:** `CCI = 0.8577` (`C=0.7963, G=0.9722, T=1.0000, S=0.8950, R=0.6248`) · `μ* = 0.05895 h⁻¹` · `CH₄ (0.95×μ*) = 4.6395 – 5.2966` · `M1–M5 = 4/5` · `strict_KEEP = NO`
- **Flags:** `METZ_TYGS_AND_NO_KINETICS` · **SPOFs:** `mthr,pth`

| Member | Modules | Pool/BSL/VFDB | `ΔG′<0` | `X_i` Window (`0.95×μ*`) | `Δμ_i` / `ΔCH₄_i` | Lost Mods | Decision |
|---|---|---|---|---|---|---|---|
| `metz` | `M4,M6a` | `Pool_B/BSL-1/VF=0` | `YES` | `0.1031 – 0.6608` | `+0.00784` / `-0.2838` | `none` | **`KEEP_WITH_FLAG`** |
| `mth` | `M4,M6a` | `Pool_B/BSL-1/VF=0` | `YES` | `0.0500 – 0.4427` | `+0.00015` / `-0.1288` | `none` | **`KEEP`** |
| `mthr` | `M4,M5,M6a` | `Pool_B/BSL-1/VF=0` | `YES` | `0.0500 – 0.6015` | `+0.02401` / `+3.5939` | `M5` | **`KEEP`** |
| `pth` | `M1,M2,M6a` | `Pool_B/BSL-1/VF=0` | `YES` | `0.1529 – 0.2641` | `+0.04997` / `+4.0964` | `M1,M2` | **`KEEP`** |

- **Consortium Gate-2 Status:** **`CONDITIONAL_PASS_PENDING_T1_AND_STAGE3`**

### `Pool_B_MIET_RUNNER_UP` — `Pool_B_K3_00005` (`Pool_B`, `MIET`, **`metz,mthr,pth`**)
- **Metrics:** `CCI = 0.8528` (`C=0.8631, G=0.9828, T=1.0000, S=0.9200, R=0.4981`) · `μ* = 0.05880 h⁻¹` · `CH₄ (0.95×μ*) = 4.7880 – 5.3196` · `M1–M5 = 4/5` · `strict_KEEP = NO`
- **Flags:** `METZ_TYGS_AND_NO_KINETICS` · **SPOFs:** `mthr,pth`

| Member | Modules | Pool/BSL/VFDB | `ΔG′<0` | `X_i` Window (`0.95×μ*`) | `Δμ_i` / `ΔCH₄_i` | Lost Mods | Decision |
|---|---|---|---|---|---|---|---|
| `metz` | `M4,M6a` | `Pool_B/BSL-1/VF=0` | `YES` | `0.1029 – 0.6989` | `+0.00770` / `-0.1733` | `none` | **`KEEP_WITH_FLAG`** |
| `mthr` | `M4,M5,M6a` | `Pool_B/BSL-1/VF=0` | `YES` | `0.0571 – 0.6533` | `+0.02494` / `+3.6908` | `M5` | **`KEEP`** |
| `pth` | `M1,M2,M6a` | `Pool_B/BSL-1/VF=0` | `YES` | `0.1526 – 0.2651` | `+0.04978` / `+4.2185` | `M1,M2` | **`KEEP`** |

- **Consortium Gate-2 Status:** **`CONDITIONAL_PASS_PENDING_T1_AND_STAGE3`**

### `BENCHMARK_DIET_2M` — `Pool_A_K2_00010` (`Pool_A`, `DIET`, **`gme,mba`**)
- **Metrics:** `CCI = 0.6398` (`C=0.6070, G=0.5918, T=1.0000, S=1.0000, R=0.0000`) · `μ* = 0.14749 h⁻¹` · `CH₄ (0.95×μ*) = 1.0209 – 6.0249` · `M1–M5 = 3/5` · `strict_KEEP = YES`
- **Flags:** `none` · **SPOFs:** `gme,mba`

| Member | Modules | Pool/BSL/VFDB | `ΔG′<0` | `X_i` Window (`0.95×μ*`) | `Δμ_i` / `ΔCH₄_i` | Lost Mods | Decision |
|---|---|---|---|---|---|---|---|
| `gme` | `M2,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `0.2280 – 0.3004` | `+0.14749` / `+3.4152` | `M2` | **`KEEP`** |
| `mba` | `M4,M5,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `0.6996 – 0.7720` | `+0.14749` / `+3.4152` | `M4,M5` | **`KEEP`** |

- **Consortium Gate-2 Status:** **`CONDITIONAL_PASS_PENDING_T1_AND_STAGE3`**

### `BENCHMARK_MIET_2M` — `Pool_A_K2_00038` (`Pool_A`, `MIET`, **`mhu,sfu`**)
- **Metrics:** `CCI = 0.5439` (`C=0.7320, G=0.3835, T=0.6501, S=0.9400, R=0.0139`) · `μ* = 0.03518 h⁻¹` · `CH₄ (0.95×μ*) = 0.6162 – 4.2986` · `M1–M5 = 3/5` · `strict_KEEP = YES`
- **Flags:** `none` · **SPOFs:** `mhu,sfu`

| Member | Modules | Pool/BSL/VFDB | `ΔG′<0` | `X_i` Window (`0.95×μ*`) | `Δμ_i` / `ΔCH₄_i` | Lost Mods | Decision |
|---|---|---|---|---|---|---|---|
| `mhu` | `M4,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `0.1371 – 0.8522` | `+0.00722` / `+4.2201` | `M4` | **`KEEP`** |
| `sfu` | `M1,M2,M6a` | `Pool_A/BSL-1/VF=0` | `YES` | `0.1478 – 0.8629` | `+0.03197` / `+4.1024` | `M1,M2` | **`KEEP`** |

- **Consortium Gate-2 Status:** **`CONDITIONAL_PASS_PENDING_T1_AND_STAGE3`**

### `BENCHMARK_POOL_B_2M` — `Pool_B_K2_00002` (`Pool_B`, `MIET`, **`mth,pth`**)
- **Metrics:** `CCI = 0.5867` (`C=0.6125, G=0.3843, T=1.0000, S=0.9200, R=0.0168`) · `μ* = 0.02695 h⁻¹` · `CH₄ (0.95×μ*) = 0.4726 – 1.9071` · `M1–M5 = 3/5` · `strict_KEEP = NO`
- **Flags:** `none` · **SPOFs:** `mth,pth`

| Member | Modules | Pool/BSL/VFDB | `ΔG′<0` | `X_i` Window (`0.95×μ*`) | `Δμ_i` / `ΔCH₄_i` | Lost Mods | Decision |
|---|---|---|---|---|---|---|---|
| `mth` | `M4,M6a` | `Pool_B/BSL-1/VF=0` | `YES` | `0.1365 – 0.5178` | `+0.00628` / `+1.6903` | `M4` | **`KEEP`** |
| `pth` | `M1,M2,M6a` | `Pool_B/BSL-1/VF=0` | `YES` | `0.4822 – 0.8635` | `+0.02664` / `+1.6335` | `M1,M2` | **`KEEP`** |

- **Consortium Gate-2 Status:** **`CONDITIONAL_PASS_PENDING_T1_AND_STAGE3`**

## Recommended Slate for Stage 11 (`dFBA` Dynamic Simulations + Controls)
1. **Primary `Pool A DIET`:** Top `#1` `CCI` + Top `#1` `strict KEEP` (zero `HOLD`/`CAUTION` flags!)
2. **Primary `Pool A MIET`:** Top `#1` `CCI` + Top `#1` `strict KEEP`
3. **Minimal `2`-Member Controls:** `gme + mba` (`DIET`), `sfu + mhu` (`MIET`), `pth + mth` (`Pool B`, `55 °C`)
4. **Redundant vs. Sub-Consortium Comparison:** compare the winning `5`-member `DIET` consortium directly against its `4`-member single-carrier sub-consortium (PDF Stage `11.1`!).
