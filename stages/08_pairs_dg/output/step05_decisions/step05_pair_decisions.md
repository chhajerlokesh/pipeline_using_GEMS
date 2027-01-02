# Stage 8 — Step 8.5: Pair-Level Feasibility Filter & Final Verdicts (`55` Pairs)

- **Generated (UTC):** `2026-12-31T20:18:08Z`
- **Verdict counts:** **`BOTH`: 2**, **`CUT_H2_COMPETITOR`: 4**, **`DIET-only`: 3**, **`MIET-only`: 17**, **`NEITHER`: 29**
- **Hard thermodynamic gate:** `ΔG′ < 0` required for every exchange a mode relies on (`35 °C`, `pH₂ = 5 Pa`; `55 °C`, `pH₂ = 10 Pa`).
- **Stage 7.6 hygiene carried through:** `gsu` `EX_cpd00106_e0 = 0`, `L-Cysteine ≥ -0.05`, `SO₄²⁻ ≥ -0.01`, `Fe³⁺ ≥ -0.01`.

| Pool | A | B | `MIP` | `MRO` | `MIET μ` | `MIET CH₄` | `ΔG′` OK | `DIET μ` | `DIET e⁻` | `DIET CH₄` | `ΔG′` OK | Verdict | Notes |
|---|---|---|---:|---:|---:|---:|---|---:|---:|---:|---|---|---|
| `Pool_A_35C` | `dpr` | `mac` | `6` | `0.0909` | `0.00000` | `+0.000` | `YES` | `0.00156` | `+0.000` | `+10.073` | `YES` | **`NEITHER`** | sub=propionate; CAUTION_SRB_COMPETITION |
| `Pool_A_35C` | `dpr` | `mba` | `5` | `0.1667` | `0.00922` | `+3.715` | `YES` | `0.00995` | `+0.000` | `+0.937` | `YES` | **`MIET-only`** | sub=propionate; CAUTION_SRB_COMPETITION |
| `Pool_A_35C` | `dpr` | `mbg` | `7` | `0.1818` | `0.01208` | `+1.615` | `YES` | `0.00216` | `+0.000` | `+0.114` | `YES` | **`MIET-only`** | sub=propionate; CAUTION_SRB_COMPETITION |
| `Pool_A_35C` | `dpr` | `mcj` | `5` | `0.2727` | `0.01333` | `+2.036` | `YES` | `0.01136` | `+0.000` | `+0.000` | `YES` | **`MIET-only`** | sub=propionate; CAUTION_SRB_COMPETITION |
| `Pool_A_35C` | `dpr` | `mfi` | `4` | `0.2400` | `0.01181` | `+1.677` | `YES` | `0.00190` | `+0.000` | `+0.124` | `YES` | **`MIET-only`** | sub=propionate; CAUTION_SRB_COMPETITION |
| `Pool_A_35C` | `dpr` | `mhu` | `5` | `0.3333` | `0.01210` | `+1.621` | `YES` | `0.00201` | `+0.000` | `+0.085` | `YES` | **`MIET-only`** | sub=propionate; CAUTION_SRB_COMPETITION |
| `Pool_A_35C` | `dpr` | `mma` | `7` | `0.1600` | `0.01489` | `+3.520` | `YES` | `0.01421` | `+0.000` | `+8.222` | `YES` | **`MIET-only`** | sub=propionate; CAUTION_SRB_COMPETITION |
| `Pool_A_35C` | `dpr` | `mvc` | `8` | `0.1739` | `0.01565` | `+3.485` | `YES` | `0.01870` | `+0.000` | `+0.433` | `YES` | **`MIET-only`** | sub=propionate; CAUTION_SRB_COMPETITION; HOLD_MISSING_KINETICS |
| `Pool_A_35C` | `gme` | `mac` | `4` | `0.2727` | `0.00494` | `+7.522` | `YES` | `0.03745` | `+16.998` | `+14.262` | `YES` | **`DIET-only`** | sub=ethanol; gme_omc_DIET_verified |
| `Pool_A_35C` | `gme` | `mba` | `3` | `0.2609` | `0.00432` | `+3.192` | `YES` | `0.09963` | `+68.118` | `+3.918` | `YES` | **`DIET-only`** | sub=ethanol; gme_omc_DIET_verified |
| `Pool_A_35C` | `gme` | `mbg` | `3` | `0.2727` | `0.00400` | `+0.142` | `YES` | `0.00173` | `+3.317` | `+0.090` | `YES` | **`NEITHER`** | sub=ethanol; gme_omc_DIET_verified |
| `Pool_A_35C` | `gme` | `mcj` | `3` | `0.2500` | `0.00813` | `+3.991` | `YES` | `0.11030` | `+80.000` | `+0.000` | `YES` | **`MIET-only`** | sub=ethanol; gme_omc_DIET_verified |
| `Pool_A_35C` | `gme` | `mfi` | `3` | `0.2222` | `0.00402` | `+0.145` | `YES` | `0.00212` | `+3.435` | `+0.098` | `YES` | **`NEITHER`** | sub=ethanol; gme_omc_DIET_verified |
| `Pool_A_35C` | `gme` | `mhu` | `4` | `0.1818` | `0.00347` | `+0.232` | `YES` | `0.00225` | `+3.565` | `+0.063` | `YES` | **`NEITHER`** | sub=ethanol; gme_omc_DIET_verified |
| `Pool_A_35C` | `gme` | `mma` | `6` | `0.2308` | `0.00813` | `+4.263` | `YES` | `0.06696` | `+50.657` | `+8.952` | `YES` | **`BOTH`** | sub=ethanol; gme_omc_DIET_verified |
| `Pool_A_35C` | `gme` | `mvc` | `6` | `0.1600` | `0.00813` | `+4.222` | `YES` | `0.10434` | `+80.000` | `+1.137` | `YES` | **`BOTH`** | sub=ethanol; HOLD_MISSING_KINETICS; gme_omc_DIET_verified |
| `Pool_A_35C` | `gsu` | `mac` | `4` | `0.1053` | `0.00804` | `+5.037` | `NO_pH2_LT_4.85Pa` | `0.01214` | `+0.000` | `+14.485` | `YES` | **`NEITHER`** | sub=acetate; SAOB_needs_pH2<4.85Pa |
| `Pool_A_35C` | `gsu` | `mba` | `3` | `0.1818` | `0.00977` | `+5.175` | `NO_pH2_LT_4.85Pa` | `0.01214` | `+0.000` | `+1.034` | `YES` | **`NEITHER`** | sub=acetate; SAOB_needs_pH2<4.85Pa |
| `Pool_A_35C` | `gsu` | `mbg` | `4` | `0.1905` | `0.00340` | `+0.253` | `NO_pH2_LT_4.85Pa` | `0.00194` | `+0.000` | `+0.104` | `YES` | **`NEITHER`** | sub=acetate; SAOB_needs_pH2<4.85Pa |
| `Pool_A_35C` | `gsu` | `mcj` | `5` | `0.2308` | `0.01339` | `+4.993` | `NO_pH2_LT_4.85Pa` | `0.01833` | `+0.516` | `+0.082` | `YES` | **`DIET-only`** | sub=acetate; SAOB_needs_pH2<4.85Pa |
| `Pool_A_35C` | `gsu` | `mfi` | `5` | `0.1818` | `0.00322` | `+0.205` | `NO_pH2_LT_4.85Pa` | `0.00186` | `+0.000` | `+0.071` | `YES` | **`NEITHER`** | sub=acetate; SAOB_needs_pH2<4.85Pa |
| `Pool_A_35C` | `gsu` | `mhu` | `6` | `0.1818` | `0.00346` | `+0.234` | `NO_pH2_LT_4.85Pa` | `0.00191` | `+0.000` | `+0.046` | `YES` | **`NEITHER`** | sub=acetate; SAOB_needs_pH2<4.85Pa |
| `Pool_A_35C` | `gsu` | `mma` | `8` | `0.1818` | `0.01333` | `+5.066` | `NO_pH2_LT_4.85Pa` | `0.02174` | `+0.000` | `+14.643` | `YES` | **`NEITHER`** | sub=acetate; SAOB_needs_pH2<4.85Pa |
| `Pool_A_35C` | `gsu` | `mvc` | `6` | `0.1739` | `0.01351` | `+5.042` | `NO_pH2_LT_4.85Pa` | `0.02453` | `+0.000` | `+2.851` | `YES` | **`NEITHER`** | sub=acetate; HOLD_MISSING_KINETICS; SAOB_needs_pH2<4.85Pa |
| `Pool_A_35C` | `sat` | `mac` | `4` | `0.2500` | `0.00000` | `+0.000` | `YES` | `0.00318` | `+0.025` | `+10.377` | `YES` | **`NEITHER`** | sub=butyrate; HOLD_SECONDARY_SYNTROPH |
| `Pool_A_35C` | `sat` | `mba` | `3` | `0.2000` | `0.00000` | `+0.000` | `YES` | `0.01853` | `+0.000` | `+0.952` | `YES` | **`NEITHER`** | sub=butyrate; HOLD_SECONDARY_SYNTROPH |
| `Pool_A_35C` | `sat` | `mbg` | `6` | `0.1905` | `0.00317` | `+0.250` | `YES` | `0.00204` | `+0.000` | `+0.094` | `YES` | **`NEITHER`** | sub=butyrate; HOLD_SECONDARY_SYNTROPH |
| `Pool_A_35C` | `sat` | `mcj` | `4` | `0.2963` | `0.00486` | `+0.674` | `YES` | `0.02560` | `+0.000` | `-0.000` | `YES` | **`NEITHER`** | sub=butyrate; HOLD_SECONDARY_SYNTROPH |
| `Pool_A_35C` | `sat` | `mfi` | `4` | `0.3636` | `0.00301` | `+0.212` | `YES` | `0.00192` | `+0.000` | `+0.012` | `YES` | **`NEITHER`** | sub=butyrate; HOLD_SECONDARY_SYNTROPH |
| `Pool_A_35C` | `sat` | `mhu` | `4` | `0.3810` | `0.00318` | `+0.206` | `YES` | `0.00230` | `+0.000` | `+0.066` | `YES` | **`NEITHER`** | sub=butyrate; HOLD_SECONDARY_SYNTROPH |
| `Pool_A_35C` | `sat` | `mma` | `6` | `0.2727` | `0.00532` | `+0.856` | `YES` | `0.02571` | `+0.000` | `+10.065` | `YES` | **`MIET-only`** | sub=butyrate; HOLD_SECONDARY_SYNTROPH |
| `Pool_A_35C` | `sat` | `mvc` | `6` | `0.2727` | `0.00530` | `+0.908` | `YES` | `0.03737` | `+0.000` | `+4.014` | `YES` | **`MIET-only`** | sub=butyrate; HOLD_SECONDARY_SYNTROPH; HOLD_MISSING_KINETICS |
| `Pool_A_35C` | `sfu` | `mac` | `5` | `0.0952` | `0.00000` | `+0.000` | `YES` | `0.00289` | `+0.000` | `+10.324` | `YES` | **`NEITHER`** | sub=propionate |
| `Pool_A_35C` | `sfu` | `mba` | `4` | `0.1000` | `0.00979` | `+3.835` | `YES` | `0.01509` | `+0.000` | `+0.526` | `YES` | **`MIET-only`** | sub=propionate |
| `Pool_A_35C` | `sfu` | `mbg` | `5` | `0.1739` | `0.01282` | `+1.708` | `YES` | `0.00198` | `+0.000` | `+0.104` | `YES` | **`MIET-only`** | sub=propionate |
| `Pool_A_35C` | `sfu` | `mcj` | `6` | `0.1818` | `0.01368` | `+2.067` | `YES` | `0.01861` | `+0.000` | `+0.235` | `YES` | **`MIET-only`** | sub=propionate |
| `Pool_A_35C` | `sfu` | `mfi` | `5` | `0.2500` | `0.01211` | `+1.703` | `YES` | `0.00181` | `+0.000` | `+0.054` | `YES` | **`MIET-only`** | sub=propionate |
| `Pool_A_35C` | `sfu` | `mhu` | `5` | `0.2609` | `0.01278` | `+1.711` | `YES` | `0.00202` | `+0.000` | `+0.062` | `YES` | **`MIET-only`** | sub=propionate |
| `Pool_A_35C` | `sfu` | `mma` | `7` | `0.2609` | `0.01532` | `+3.664` | `YES` | `0.01440` | `+0.000` | `+9.956` | `YES` | **`MIET-only`** | sub=propionate |
| `Pool_A_35C` | `sfu` | `mvc` | `6` | `0.1818` | `0.01641` | `+3.614` | `YES` | `0.02280` | `+0.000` | `+1.141` | `YES` | **`MIET-only`** | sub=propionate; HOLD_MISSING_KINETICS |
| `Pool_A_35C` | `swo` | `mac` | `3` | `0.1905` | `0.00000` | `+0.000` | `YES` | `0.00054` | `+0.000` | `+10.061` | `YES` | **`NEITHER`** | sub=butyrate |
| `Pool_A_35C` | `swo` | `mba` | `3` | `0.1739` | `0.00000` | `+0.000` | `YES` | `0.00672` | `+0.000` | `+0.360` | `YES` | **`NEITHER`** | sub=butyrate |
| `Pool_A_35C` | `swo` | `mbg` | `5` | `0.1739` | `0.00187` | `+0.163` | `YES` | `0.00080` | `+0.000` | `+0.092` | `YES` | **`NEITHER`** | sub=butyrate |
| `Pool_A_35C` | `swo` | `mcj` | `3` | `0.2400` | `0.00324` | `+0.284` | `YES` | `0.00672` | `+0.000` | `+0.065` | `YES` | **`NEITHER`** | sub=butyrate |
| `Pool_A_35C` | `swo` | `mfi` | `3` | `0.2143` | `0.00171` | `+0.185` | `YES` | `0.00077` | `+0.000` | `+0.092` | `YES` | **`NEITHER`** | sub=butyrate |
| `Pool_A_35C` | `swo` | `mhu` | `2` | `0.3200` | `0.00174` | `+0.141` | `YES` | `0.00074` | `+0.000` | `+0.057` | `YES` | **`NEITHER`** | sub=butyrate |
| `Pool_A_35C` | `swo` | `mma` | `3` | `0.2500` | `0.00236` | `+0.629` | `YES` | `0.00672` | `+0.000` | `+6.865` | `YES` | **`NEITHER`** | sub=butyrate |
| `Pool_A_35C` | `swo` | `mvc` | `3` | `0.3200` | `0.00270` | `+0.638` | `YES` | `0.00672` | `+0.000` | `+1.010` | `YES` | **`NEITHER`** | sub=butyrate; HOLD_MISSING_KINETICS |
| `Pool_B_55C` | `pth` | `metz` | `6` | `0.2500` | `0.00261` | `+0.134` | `YES` | `0.00121` | `+0.000` | `+0.059` | `YES` | **`NEITHER`** | sub=propionate; TYGS_AND_KINETICS_PENDING |
| `Pool_B_55C` | `pth` | `mth` | `4` | `0.3750` | `0.00271` | `+1.305` | `YES` | `0.00061` | `+0.000` | `+0.073` | `YES` | **`NEITHER`** | sub=propionate |
| `Pool_B_55C` | `pth` | `mthr` | `5` | `0.2727` | `0.00272` | `+0.389` | `YES` | `0.01184` | `+0.000` | `+9.388` | `YES` | **`NEITHER`** | sub=propionate |
| `Pool_A_35C` | `mbg` | `mfi` | `5` | `0.6667` | `0.03240` | `+9.144` | `NA` | `0.00136` | `+0.000` | `+0.095` | `NA` | **`CUT_H2_COMPETITOR`** | Two hydrogenotrophs compete for H2 (no cross-feeding); cut as designed pair, may co-occur in Stage 9. |
| `Pool_A_35C` | `mbg` | `mhu` | `5` | `0.4286` | `0.02913` | `+9.422` | `NA` | `0.00143` | `+0.000` | `+0.097` | `NA` | **`CUT_H2_COMPETITOR`** | Two hydrogenotrophs compete for H2 (no cross-feeding); cut as designed pair, may co-occur in Stage 9. |
| `Pool_A_35C` | `mfi` | `mhu` | `4` | `0.5333` | `0.03252` | `+9.180` | `NA` | `0.00136` | `+0.000` | `+0.096` | `NA` | **`CUT_H2_COMPETITOR`** | Two hydrogenotrophs compete for H2 (no cross-feeding); cut as designed pair, may co-occur in Stage 9. |
| `Pool_B_55C` | `metz` | `mth` | `3` | `0.1818` | `0.03099` | `+9.000` | `NA` | `0.00043` | `+0.000` | `+0.135` | `NA` | **`CUT_H2_COMPETITOR`** | Two hydrogenotrophs compete for H2 (no cross-feeding); cut as designed pair, may co-occur in Stage 9. |
