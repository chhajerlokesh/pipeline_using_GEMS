# Stage 5 — Step 5.4: Methanogenesis (`M4`/`M5`) Curation & Functional `CH4` Test (`11 / 11` Archaea)

- **Generated (UTC):** `2026-12-31T11:57:29Z`
- **Rule (PDF p. 12):** Verify every methanogen model contains balanced `M4`/`M5` reactions, cofactors (`CoM, CoB, F420, H4MPT, MFR`), and energy-conserving steps (`MTR, HDR, ECH/EHA/EHB, RNF/FPO, ATPS`).
- **Functional FBA tests:** `M4` = `H2 (-40) + CO2 (-25)` (+ trace `Ac -0.5` for mixotrophs); `M5` = `Acetate (-20)` (`H2 = 0`).

| Code | Guild (109-DOI) | Wolfe (`M4`) | `M5` | `MCR` Balance | `HDR` | Cof | `ACK/PTA/ACS` | `FRH/FDH/ECH/RNF` | `M4` `CH4` (`μ`) | `M5` `CH4` (`μ`) | Flags |
|---|---|---|---|---|---:|---|---|---|---|---|---|
| `mac` | `M5_ACETOCLAST_NO_H2` | `1/7` | `3/5` | `BALANCED` | `2` | `4/5` | `0/4/0` | `0/0/0/1` | `2.900` (`0.03367`) | `2.900` (`0.03367`) | `REVIEW_UNEXPECTED_H2_CH4_IN_NON_H2_GUILD` |
| `mba` | `M4_M5_MIXOTROPH` | `5/7` | `4/5` | `BALANCED` | `1` | `5/5` | `1/4/0` | `4/0/1/0` | `10.500` (`0.04356`) | `20.000` (`0.08713`) | `CLEAN_OK` |
| `mbg` | `M4_HYDROGENOTROPH` | `5/7` | `4/5` | `BALANCED` | `4` | `5/5` | `0/0/2` | `2/0/1/0` | `10.700` (`0.07042`) | `17.457` (`0.07042`) | `REVIEW_UNEXPECTED_AC_CH4_IN_HYDROGENOTROPH` |
| `mcj` | `M5_OBLIGATE_ACETOCLAST` | `7/7` | `5/5` | `BALANCED` | `3` | `5/5` | `0/0/2` | `1/1/1/0` | `0.840` (`0.00712`) | `20.150` (`0.07092`) | `CLEAN_OK` |
| `metz` | `M4_HYDROGENOTROPH_AC_ASSIM` | `7/7` | `4/5` | `BALANCED` | `5` | `5/5` | `0/0/0` | `2/0/1/0` | `10.625` (`0.05855`) | `0.179` (`0.00184`) | `CLEAN_OK` |
| `mfi` | `M4_HYDROGENOTROPH` | `7/7` | `5/5` | `BALANCED` | `5` | `5/5` | `0/0/2` | `2/0/1/0` | `25.750` (`0.19915`) | `35.219` (`0.22503`) | `REVIEW_UNEXPECTED_AC_CH4_IN_HYDROGENOTROPH` |
| `mhu` | `M4_HYDROGENOTROPH` | `6/7` | `3/5` | `BALANCED` | `1` | `5/5` | `1/4/3` | `3/1/1/0` | `0.000` (`0.00000`) | `0.000` (`0.00000`) | `LOW_OR_ZERO_M4_CH4_TEST` |
| `mma` | `M4_M5_MIXOTROPH` | `7/7` | `5/5` | `BALANCED` | `6` | `5/5` | `1/1/2` | `2/3/1/0` | `18.125` (`0.05402`) | `27.625` (`0.07928`) | `CLEAN_OK` |
| `mth` | `M4_HYDROGENOTROPH_NO_FDHC` | `7/7` | `5/5` | `BALANCED` | `1` | `5/5` | `0/5/9` | `5/2/2/0` | `765.000` (`9.45867`) | `750.000` (`9.27321`) | `NOTE_iMTD22IC_has_fdhAB_but_no_fdhC_gene;REVIEW_UNEXPECTED_AC_CH4_IN_HYDROGENOTROPH` |
| `mthr` | `M5_ACETOCLAST_NO_H2` | `7/7` | `5/5` | `BALANCED` | `6` | `5/5` | `1/1/2` | `2/3/1/0` | `10.625` (`0.22329`) | `20.125` (`0.22329`) | `REVIEW_UNEXPECTED_H2_CH4_IN_NON_H2_GUILD` |
| `mvc` | `M4_M5_MIXOTROPH` | `7/7` | `5/5` | `BALANCED` | `6` | `5/5` | `1/1/2` | `2/3/1/0` | `33.125` (`0.22329`) | `42.625` (`0.22329`) | `CLEAN_OK` |
