# Stage 12 — Step 12.1: Specified Consortia, Members, Roles & Reactor Conditions (v2 Remediated)

> **Designation:** Preliminary in-silico consortium design, pending experimental calibration.
> **Generated (UTC):** `2027-01-01T14:46:35Z` | **Mode:** Documentation only (no simulation)
> **M5 verification:** Physiology-filtered `M5` uses `m5_catabolic_confirmed_for_stage4 == 'YES'` (`TRUE_ACETOCLAST`: `mac, mba, mcj, mma, mthr, mvc`; 5 hydrogenotroph FPs excluded); **all `11/11` `M1–M5` counts cross-asserted identically against Stage 9 `step01_candidates_gated_2659.tsv`!**

## 1. Specified Consortium Portfolio (`11` entries)

| Consortium | Mode | Role | K | Members | M1–M5 | Redundant (≥2) | Sole (1) | Strict KEEP | Flags | CCI (`raw / −0.05 / −0.10`) | SPOF | PyCoMo XML |
|---|---|---|---:|---|---|---|---|---|---|---|---:|---|
| `Pool_A_K5_02154` | DIET | `PRIMARY_POOL_A_DIET_VIRTUAL_TIE1_0SPOF` | 5 | `dpr,gme,mac,mma,sfu` | 5/5 (M1,M2,M3,M4,M5) | `M1,M2,M3,M4,M5,M6a` | `none` | NO | 1 (`dpr:CAUTION_SRB_NO_SULFATE`) | `0.9097` / `0.8597` / `0.8097` | `none` | `Pool_A_K5_02154__DIET.xml` |
| `Pool_A_K5_01536` | DIET | `PRIMARY_POOL_A_DIET_RAW_AND_PEN005_TIE1` | 5 | `gme,mcj,mma,mvc,sfu` | 5/5 (M1,M2,M3,M4,M5) | `M2,M3,M4,M5,M6a` | `M1` | NO | 1 (`mvc:HOLD_MISSING_KINETICS`) | `0.9094` / `0.8594` / `0.8094` | `gme` | `Pool_A_K5_01536__DIET.xml` |
| `Pool_A_K3_00615` | DIET | `PRIMARY_POOL_A_DIET_STRICT_KEEP_0FLAG` | 3 | `gme,mma,sfu` | 5/5 (M1,M2,M3,M4,M5) | `M2,M6a` | `M1,M3,M4,M5` | YES | 0 (`none`) | `0.8350` / `0.8350` / `0.8350` | `mma` | `Pool_A_K3_00615__DIET.xml` |
| `Pool_A_K5_01532` | MIET | `PRIMARY_POOL_A_MIET_STRICT_KEEP_0FLAG_0SPOF` | 5 | `gme,mcj,mfi,mma,sfu` | 5/5 (M1,M2,M3,M4,M5) | `M2,M4,M5,M6a` | `M1,M3` | YES | 0 (`none`) | `0.8586` / `0.8586` / `0.8586` | `none` | `Pool_A_K5_01532__MIET.xml` |
| `Pool_A_K5_01147` | MIET | `PRIMARY_POOL_A_MIET_RAW_TOP1_0SPOF` | 5 | `dpr,gme,mfi,mma,mvc` | 5/5 (M1,M2,M3,M4,M5) | `M2,M3,M4,M5,M6a` | `M1` | NO | 2 (`dpr:CAUTION_SRB_NO_SULFATE; mvc:HOLD_MISSING_KINETICS`) | `0.8688` / `0.7688` / `0.6688` | `none` | `Pool_A_K5_01147__MIET.xml` |
| `Pool_B_K4_00007` | MIET | `PRIMARY_POOL_B_55C_MIET_TOP1` | 4 | `metz,mth,mthr,pth` | 4/5 (M1,M2,M4,M5) | `M4,M6a` | `M1,M2,M5` | NO | 1 (`metz:TYGS_AND_NO_KINETICS`) | `0.8577` / `0.8077` / `0.7577` | `mthr,pth` | `Pool_B_K4_00007__MIET.xml` |
| `Pool_B_K3_00005` | MIET | `RUNNER_UP_POOL_B_55C_MIET` | 3 | `metz,mthr,pth` | 4/5 (M1,M2,M4,M5) | `M4,M6a` | `M1,M2,M5` | NO | 1 (`metz:TYGS_AND_NO_KINETICS`) | `0.8528` / `0.8028` / `0.7528` | `mthr,pth` | `Pool_B_K3_00005__MIET.xml` |
| `Pool_A_K4_01955` | DIET | `SUBCONSORTIUM_02154_MINUS_MAC_REDUNDANCY_TEST` | 4 | `dpr,gme,mma,sfu` | 5/5 (M1,M2,M3,M4,M5) | `M1,M2,M6a` | `M3,M4,M5` | NO | 1 (`dpr:CAUTION (SRB Competition Risk)`) | `NOT_IN_CORE51` / `NOT_IN_CORE51` / `NOT_IN_CORE51` | `NOT_IN_CORE51` | `Pool_A_K4_01955__DIET.xml` |
| `Pool_A_K2_00010` | DIET | `LITERATURE_CONTROL_DIET_2M` | 2 | `gme,mba` | 3/5 (M2,M4,M5) | `M6a` | `M2,M4,M5` | YES | 0 (`none`) | `0.6398` / `0.6398` / `0.6398` | `gme,mba` | `Pool_A_K2_gme_mba__DIET.xml` |
| `Pool_A_K2_00038` | MIET | `LITERATURE_CONTROL_MIET_2M` | 2 | `mhu,sfu` | 3/5 (M1,M2,M4) | `M6a` | `M1,M2,M4` | YES | 0 (`none`) | `0.5439` / `0.5439` / `0.5439` | `mhu,sfu` | `Pool_A_K2_sfu_mhu__MIET.xml` |
| `Pool_B_K2_00002` | MIET | `LITERATURE_CONTROL_POOL_B_2M` | 2 | `mth,pth` | 3/5 (M1,M2,M4) | `M6a` | `M1,M2,M4` | NO | 0 (`none`) | `0.5867` / `0.5867` / `0.5867` | `mth,pth` | `Pool_B_K2_pth_mth__MIET.xml` |

> **Note on `Pool_B` `strict_keep_only = NO`:** Reflects the Stage 4.5 `POOL B ONLY` tag (not a safety or BSL veto). All 4 Pool B strains are literature `BSL-1` with `0` strict VFDB hits.
> **Note on `mac + mcj` salinity:** **`0/11`** specified consortia contain both `mac` and `mcj` together; salinity notes in `step12_01_consortia_overview.tsv` are now member-specific.
> **Note on `Pool_A_K5_02154` & `Pool_A_K4_01955` Gate-2 governance:** Neither was in Stage 9.9's `9`-consortium CSV; a supplemental 5-criterion review is recorded in [step12_01_02154_01955_gate2_addendum.tsv](step12_01_02154_01955_gate2_addendum.tsv) (still `CONDITIONAL_HOLD_PENDING_T1_AND_SAFETY` alongside Stage 3 `INCOMPLETE`).
> **Note on literature guild vs strict `1.00` KO markers:** `functional_guild_lit` reflects the 109-DOI literature role (e.g., `gme` `M3, M6b`), whereas `modules_full_phys_filtered` lists strict `1.00` KO marker-set hits (`gme`: `M2, M6a`; `M3 = 4/5 partial`; `M6b_EET = 4/4`). See `guild_vs_modules_note` column.

## 2. Pool C Negative-Control / Hard-Veto Strains (Strictly Excluded From Reactor Consortia)
| Code | Organism | NCBI Acc | BSL (109-DOI) | VFDB strict | Reason Isolated in Pool C |
|---|---|---|---|---:|---|
| `pae` | *Pseudomonas aeruginosa* | `GCF_000006765.1` | BSL-2 (PATHOGEN) | 408 | HARD_VETO_BSL2_AND_HIGH_VFDB_ISOLATED_POOL_C |
| `smar` | *Serratia marcescens* | `GCF_000828775.1` | BSL-2 (PATHOGEN) | 52 | HARD_VETO_BSL2_AND_HIGH_VFDB_ISOLATED_POOL_C |
| `ppu` | *Pseudomonas putida* | `GCF_042159195.1` | BSL-1 (HV1) | 170 | HIGH_VFDB_MOTILITY_T6SS_AEROBE_ISOLATED_POOL_C |
| `cgt` | *Corynebacterium glutamicum* | `GCF_000011325.1` | BSL-1 | 15 | NO_BSL2_NO_TOXINS_T3SS |
| `son` | *Shewanella oneidensis* | `GCF_000146165.2` | BSL-1 | 8 | NO_BSL2_NO_TOXINS_T3SS |
