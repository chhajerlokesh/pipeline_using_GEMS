# Stage 8 — Step 8.1: Official `SMETANA 1.2.1` (`MIP` & `MRO`, `SCIP` MILP) — All `55` Same-Pool Pairs

- **Generated (UTC):** `2026-12-31T20:17:08Z` | **Elapsed:** `51.9 s`
- **Scope:** **`48`** Pool A (`6 ox × 8 meth`) + **`3`** Pool B (`1 ox × 3 meth`) + **`4`** H₂-competitor negative controls = **`55` pairs** (`55/55` `OK`).
- **Settings:** Namespace-harmonized `step00_harmonized/*.xml` (`98.3%` mapped), `O₂ = 0`, `gsu` fumarate `= 0`, `e_diet = 0`, `use_lp=False` (`SCIP` MILP), `min_growth = 0.01 h⁻¹` (fallback `0.002` recorded).
- **Sanity check (OX–METH vs H₂-competitors):** OX–METH mean `MIP = 4.71`, `MRO = 0.224` **vs** H₂-competitors mean `MIP = 4.25`, `MRO = 0.453`!

| Pool | Member A | Member B | Type | `min_g` | `MIP` | `MRO` | Status |
|---|---|---|---|---:|---:|---:|---|
| `Pool_A_35C` | `dpr` | `mac` | `OX_METH` | `0.010` | **`6`** | `0.0909` | `OK` |
| `Pool_A_35C` | `dpr` | `mba` | `OX_METH` | `0.010` | **`5`** | `0.1667` | `OK` |
| `Pool_A_35C` | `dpr` | `mbg` | `OX_METH` | `0.010` | **`7`** | `0.1818` | `OK` |
| `Pool_A_35C` | `dpr` | `mcj` | `OX_METH` | `0.010` | **`5`** | `0.2727` | `OK` |
| `Pool_A_35C` | `dpr` | `mfi` | `OX_METH` | `0.010` | **`4`** | `0.2400` | `OK` |
| `Pool_A_35C` | `dpr` | `mhu` | `OX_METH` | `0.010` | **`5`** | `0.3333` | `OK` |
| `Pool_A_35C` | `dpr` | `mma` | `OX_METH` | `0.010` | **`7`** | `0.1600` | `OK` |
| `Pool_A_35C` | `dpr` | `mvc` | `OX_METH` | `0.010` | **`8`** | `0.1739` | `OK` |
| `Pool_A_35C` | `gme` | `mac` | `OX_METH` | `0.010` | **`4`** | `0.2727` | `OK` |
| `Pool_A_35C` | `gme` | `mba` | `OX_METH` | `0.010` | **`3`** | `0.2609` | `OK` |
| `Pool_A_35C` | `gme` | `mbg` | `OX_METH` | `0.010` | **`3`** | `0.2727` | `OK` |
| `Pool_A_35C` | `gme` | `mcj` | `OX_METH` | `0.010` | **`3`** | `0.2500` | `OK` |
| `Pool_A_35C` | `gme` | `mfi` | `OX_METH` | `0.010` | **`3`** | `0.2222` | `OK` |
| `Pool_A_35C` | `gme` | `mhu` | `OX_METH` | `0.010` | **`4`** | `0.1818` | `OK` |
| `Pool_A_35C` | `gme` | `mma` | `OX_METH` | `0.010` | **`6`** | `0.2308` | `OK` |
| `Pool_A_35C` | `gme` | `mvc` | `OX_METH` | `0.010` | **`6`** | `0.1600` | `OK` |
| `Pool_A_35C` | `gsu` | `mac` | `OX_METH` | `0.010` | **`4`** | `0.1053` | `OK` |
| `Pool_A_35C` | `gsu` | `mba` | `OX_METH` | `0.010` | **`3`** | `0.1818` | `OK` |
| `Pool_A_35C` | `gsu` | `mbg` | `OX_METH` | `0.010` | **`4`** | `0.1905` | `OK` |
| `Pool_A_35C` | `gsu` | `mcj` | `OX_METH` | `0.010` | **`5`** | `0.2308` | `OK` |
| `Pool_A_35C` | `gsu` | `mfi` | `OX_METH` | `0.010` | **`5`** | `0.1818` | `OK` |
| `Pool_A_35C` | `gsu` | `mhu` | `OX_METH` | `0.010` | **`6`** | `0.1818` | `OK` |
| `Pool_A_35C` | `gsu` | `mma` | `OX_METH` | `0.010` | **`8`** | `0.1818` | `OK` |
| `Pool_A_35C` | `gsu` | `mvc` | `OX_METH` | `0.010` | **`6`** | `0.1739` | `OK` |
| `Pool_A_35C` | `sat` | `mac` | `OX_METH` | `0.010` | **`4`** | `0.2500` | `OK` |
| `Pool_A_35C` | `sat` | `mba` | `OX_METH` | `0.010` | **`3`** | `0.2000` | `OK` |
| `Pool_A_35C` | `sat` | `mbg` | `OX_METH` | `0.010` | **`6`** | `0.1905` | `OK` |
| `Pool_A_35C` | `sat` | `mcj` | `OX_METH` | `0.010` | **`4`** | `0.2963` | `OK` |
| `Pool_A_35C` | `sat` | `mfi` | `OX_METH` | `0.010` | **`4`** | `0.3636` | `OK` |
| `Pool_A_35C` | `sat` | `mhu` | `OX_METH` | `0.010` | **`4`** | `0.3810` | `OK` |
| `Pool_A_35C` | `sat` | `mma` | `OX_METH` | `0.010` | **`6`** | `0.2727` | `OK` |
| `Pool_A_35C` | `sat` | `mvc` | `OX_METH` | `0.010` | **`6`** | `0.2727` | `OK` |
| `Pool_A_35C` | `sfu` | `mac` | `OX_METH` | `0.010` | **`5`** | `0.0952` | `OK` |
| `Pool_A_35C` | `sfu` | `mba` | `OX_METH` | `0.010` | **`4`** | `0.1000` | `OK` |
| `Pool_A_35C` | `sfu` | `mbg` | `OX_METH` | `0.010` | **`5`** | `0.1739` | `OK` |
| `Pool_A_35C` | `sfu` | `mcj` | `OX_METH` | `0.010` | **`6`** | `0.1818` | `OK` |
| `Pool_A_35C` | `sfu` | `mfi` | `OX_METH` | `0.010` | **`5`** | `0.2500` | `OK` |
| `Pool_A_35C` | `sfu` | `mhu` | `OX_METH` | `0.010` | **`5`** | `0.2609` | `OK` |
| `Pool_A_35C` | `sfu` | `mma` | `OX_METH` | `0.010` | **`7`** | `0.2609` | `OK` |
| `Pool_A_35C` | `sfu` | `mvc` | `OX_METH` | `0.010` | **`6`** | `0.1818` | `OK` |
| `Pool_A_35C` | `swo` | `mac` | `OX_METH` | `0.010` | **`3`** | `0.1905` | `OK` |
| `Pool_A_35C` | `swo` | `mba` | `OX_METH` | `0.010` | **`3`** | `0.1739` | `OK` |
| `Pool_A_35C` | `swo` | `mbg` | `OX_METH` | `0.010` | **`5`** | `0.1739` | `OK` |
| `Pool_A_35C` | `swo` | `mcj` | `OX_METH` | `0.010` | **`3`** | `0.2400` | `OK` |
| `Pool_A_35C` | `swo` | `mfi` | `OX_METH` | `0.010` | **`3`** | `0.2143` | `OK` |
| `Pool_A_35C` | `swo` | `mhu` | `OX_METH` | `0.010` | **`2`** | `0.3200` | `OK` |
| `Pool_A_35C` | `swo` | `mma` | `OX_METH` | `0.010` | **`3`** | `0.2500` | `OK` |
| `Pool_A_35C` | `swo` | `mvc` | `OX_METH` | `0.010` | **`3`** | `0.3200` | `OK` |
| `Pool_B_55C` | `pth` | `metz` | `OX_METH` | `0.010` | **`6`** | `0.2500` | `OK` |
| `Pool_B_55C` | `pth` | `mth` | `OX_METH` | `0.010` | **`4`** | `0.3750` | `OK` |
| `Pool_B_55C` | `pth` | `mthr` | `OX_METH` | `0.010` | **`5`** | `0.2727` | `OK` |
| `Pool_A_35C` | `mbg` | `mfi` | `H2_COMPETITOR` | `0.010` | **`5`** | `0.6667` | `OK` |
| `Pool_A_35C` | `mbg` | `mhu` | `H2_COMPETITOR` | `0.010` | **`5`** | `0.4286` | `OK` |
| `Pool_A_35C` | `mfi` | `mhu` | `H2_COMPETITOR` | `0.010` | **`4`** | `0.5333` | `OK` |
| `Pool_B_55C` | `metz` | `mth` | `H2_COMPETITOR` | `0.010` | **`3`** | `0.1818` | `OK` |
