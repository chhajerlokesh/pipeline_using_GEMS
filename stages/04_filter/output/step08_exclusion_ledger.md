# Stage 4 — Step 4.8: Frozen Exclusion Ledger (v2 — 109-DOI + VFDB Verified, 27/27)

- **Generated (UTC):** `2026-12-31T07:37:07Z`
- **Active `Pool_A` (`35 °C`):** **`14`** strains (`6` ox: `dpr, gme, gsu, sat, sfu, swo` × `8` meth: `mac, mba, mbg, mcj, mfi, mhu, mma, mvc` → **`2,652`** consortia; strict `KEEP`-only `4×7` = **`742`**)
- **Active `Pool_B` (`55 °C`):** **`4`** strains (`1` ox: `pth` × `3` meth: `metz, mth, mthr` → **`7`** consortia)
- **`Pool_C` (negative controls / outside reactor):** **`5`** strains (`cgt`, `pae`, `ppu`, `smar`, `son`)
- **Excluded:** **`4`** strains (`ckl` chain elongator veto, `dsy` dechlorinator, `mmp` marine salinity, `rfr` `Tmax<35 °C` & no AD DIET)
- **Total active GEMs for Stage 5:** **`18`** (`7` Bacteria + `11` Archaea) — down from `21` in v1!

| Code | Name | Pool | Role | Verdict | BSL | VFDB (80/80) | Deciding Number | Notes |
|---|---|---|---|---|---|---:|---|---|
| `cgt` | *Corynebacterium glutamicum* | `Pool_C` | `EXCLUDED_OR_CONTROL` | **`VETO_AEROBIC_POOL_C`** | `BSL-1` | `15` | `O2=aerobic_preferred; BSL=BSL-1; VFDB=15` | VETO (Aerobic) — isolated outside anaerobic reactor |
| `ckl` | *Clostridium kluyveri* | `EXCLUDED_CHAIN_ELONGATOR` | `EXCLUDED_COMPETITOR` | **`VETO_CHAIN_ELONGATOR`** | `BSL-1` | `3` | `Ac Ks=3.80 mM; But KI=124.7 mM; mu=0.240 h-1` | Misclassified reverse beta-oxidation chain elongator (EtOH+Ac -> butyrate/caproate; diverts carbon from CH4) |
| `dpr` | *Desulfobulbus propionicus* | `Pool_A` | `OXIDISER` | **`INCLUDED_POOL_A_CAUTION`** | `BSL-1` | `0` | `T=10.0-43.0 C; pH=6.0-8.6; mu=0.110 h-1` | CAUTION (SRB Competition Risk) |
| `dsy` | *Desulfitobacterium hafniense* | `EXCLUDED_OFF_TARGET` | `EXCLUDED_OFF_TARGET` | **`EXCLUDED_DECHLORINATOR`** | `BSL-1` | `5` | `H2 thr < methanogens; anode 400 mW/m2; kinetics NR` | Off-target organohalide-respiring dechlorinator (bioremediation, not methanogenic DIET) |
| `gme` | *Geobacter metallireducens* | `Pool_A` | `OXIDISER` | **`INCLUDED_POOL_A_KEEP`** | `BSL-1` | `0` | `T=15.0-40.0 C; pH=6.5-7.5; mu=0.060 h-1` | KEEP (Pool A DIET Donor Core); PASS_SUBOPTIMAL_COOL_OR_WARM |
| `gsu` | *Geobacter sulfurreducens* | `Pool_A` | `OXIDISER` | **`INCLUDED_POOL_A_KEEP`** | `BSL-1` | `0` | `T=25.0-35.0 C; pH=6.0-8.1; mu=0.090 h-1` | KEEP (Pool A DIET / Ac Donor); PASS_UPPER_EDGE; G:M1_4/5_vs_Lit:NO_propionate |
| `mac` | *Methanosarcina acetivorans* | `Pool_A` | `METHANOGEN` | **`INCLUDED_POOL_A_KEEP`** | `BSL-1` | `0` | `T=20.0-45.0 C; pH=6.0-8.0; mu=0.029 h-1` | KEEP (Pool A Salinity Check); FLAG_MODERATE_SALT_OPT |
| `mba` | *Methanosarcina barkeri* | `Pool_A` | `METHANOGEN` | **`INCLUDED_POOL_A_KEEP`** | `BSL-1` | `0` | `T=15.0-45.0 C; pH=5.0-7.5; mu=0.021 h-1` | KEEP (Pool A Core); FLAG_PH_OPT_SHIFT_0.70; FLAG_MODERATE_SALT_OPT |
| `mbg` | *Methanoculleus bourgensis* | `Pool_A` | `METHANOGEN` | **`INCLUDED_POOL_A_KEEP`** | `BSL-1` | `0` | `T=25.0-50.0 C; pH=6.2-8.0; mu=0.010 h-1` | KEEP (Pool A MIET / H2 Sink); PASS_SUBOPTIMAL_COOL_OR_WARM; M5_raw_4/4_is_biosynthetic_acs_ONLY |
| `mcj` | *Methanothrix soehngenii* | `Pool_A` | `METHANOGEN` | **`INCLUDED_POOL_A_KEEP`** | `BSL-1` | `0` | `T=25.0-45.0 C; pH=6.8-8.3; mu=0.030 h-1` | KEEP (Pool A High-Affinity Ac); FLAG_PH_OPT_SHIFT_0.60; FLAG_FRESHWATER_SALT_SENSITIVE |
| `metz` | *Methanothermobacter sp. MT-2* | `Pool_B` | `METHANOGEN` | **`INCLUDED_POOL_B_NO_KINETICS`** | `BSL-1` | `0` | `T=40.0-75.0 C; pH=6.8-7.8; mu=NR h-1` | POOL B ONLY (No Kinetics); PASS_SUBOPTIMAL_COOL; M5_raw_4/4_is_biosynthetic_acs_ONLY |
| `mfi` | *Methanobacterium formicicum* | `Pool_A` | `METHANOGEN` | **`INCLUDED_POOL_A_KEEP`** | `BSL-1` | `0` | `T=28.0-45.0 C; pH=6.5-8.6; mu=0.063 h-1` | KEEP (MIET Benchmark / Competitor); FLAG_PH_OPT_SHIFT_0.60; M5_raw_4/4_is_biosynthetic_acs_ONLY |
| `mhu` | *Methanospirillum hungatei* | `Pool_A` | `METHANOGEN` | **`INCLUDED_POOL_A_KEEP`** | `BSL-1` | `0` | `T=20.0-45.0 C; pH=5.5-7.5; mu=0.034 h-1` | KEEP (Pool A MIET Partner); M5_raw_4/4_is_biosynthetic_acs_ONLY |
| `mma` | *Methanosarcina mazei* | `Pool_A` | `METHANOGEN` | **`INCLUDED_POOL_A_KEEP`** | `BSL-1` | `0` | `T=10.0-45.0 C; pH=6.0-8.3; mu=0.022 h-1` | KEEP (Pool A Candidate) |
| `mmp` | *Methanococcus maripaludis* | `EXCLUDED_MARINE_SALINITY` | `EXCLUDED_SALINITY` | **`EXCLUDED_MARINE_SALINITY`** | `BSL-1` | `0` | `Marine ~0.3-0.4 M NaCl; Form Kf=3.60 mM; mu=0.230 h-1` | Marine salinity requirement incompatible with freshwater AD / mcj (eliminated 344 salinity-clash consortia) |
| `mth` | *Methanothermobacter thermautotrophicus* | `Pool_B` | `METHANOGEN` | **`INCLUDED_POOL_B`** | `BSL-1` | `0` | `T=40.0-75.0 C; pH=6.0-8.7; mu=0.360 h-1` | POOL B ONLY (Thermophilic); PASS_SUBOPTIMAL_COOL; M5_raw_4/4_is_biosynthetic_acs_ONLY |
| `mthr` | *Methanosarcina thermophila* | `Pool_B` | `METHANOGEN` | **`INCLUDED_POOL_B`** | `BSL-1` | `0` | `T=30.0-55.0 C; pH=6.0-8.0; mu=0.030 h-1` | POOL B ONLY (Thermophilic); PASS_SPANS_BOTH_ASSIGNED_NEAREST_OPT |
| `mvc` | *Methanosarcina vacuolata* | `Pool_A` | `METHANOGEN` | **`INCLUDED_POOL_A_HOLD`** | `BSL-1` | `0` | `T=18.0-42.0 C; pH=6.0-8.0; mu=NR h-1` | HOLD (Missing Kinetics) |
| `pae` | *Pseudomonas aeruginosa* | `Pool_C` | `EXCLUDED_OR_CONTROL` | **`HARD_VETO_BSL2_PATHOGEN`** | `BSL-2 (PATHOGEN)` | `408` | `O2=facultative_pathogen; BSL=BSL-2 (PATHOGEN); VFDB=408` | HARD VETO (BSL-2 Pathogen) — isolated outside anaerobic reactor |
| `ppu` | *Pseudomonas putida* | `Pool_C` | `EXCLUDED_OR_CONTROL` | **`VETO_AEROBIC_POOL_C`** | `BSL-1 (HV1)` | `170` | `O2=obligate_aerobe; BSL=BSL-1 (HV1); VFDB=170` | VETO (Obligate Aerobe) — isolated outside anaerobic reactor |
| `pth` | *Pelotomaculum thermopropionicum* | `Pool_B` | `OXIDISER` | **`INCLUDED_POOL_B`** | `BSL-1` | `0` | `T=45.0-65.0 C; pH=6.5-8.0; mu=0.007 h-1` | POOL B ONLY (Thermophilic) |
| `rfr` | *Rhodoferax ferrireducens* | `EXCLUDED_TEMP_AND_NO_DIET` | `EXCLUDED_OR_CONTROL` | **`EXCLUDED_TEMP_AND_NO_DIET`** | `BSL-1` | `1` | `Tmax=30.0 C < 35.0 C; anode EET 83% CE` | Fails Pool A 35 C ceiling AND lacks proven methanogenic AD DIET evidence |
| `sat` | *Syntrophus aciditrophicus* | `Pool_A` | `OXIDISER` | **`INCLUDED_POOL_A_HOLD`** | `BSL-1` | `0` | `T=25.0-40.0 C; pH=6.5-7.8; mu=0.025 h-1` | HOLD (Secondary Syntroph); Lit:YES_butyrate_vs_G:M2_2/5_annotation_gap |
| `sfu` | *Syntrophobacter fumaroxidans* | `Pool_A` | `OXIDISER` | **`INCLUDED_POOL_A_KEEP`** | `BSL-1` | `0` | `T=20.0-40.0 C; pH=6.0-8.0; mu=0.003 h-1` | KEEP (Pool A VFA-DIET Core) |
| `smar` | *Serratia marcescens* | `Pool_C` | `EXCLUDED_OR_CONTROL` | **`HARD_VETO_BSL2_PATHOGEN`** | `BSL-2 (PATHOGEN)` | `52` | `O2=facultative_pathogen; BSL=BSL-2 (PATHOGEN); VFDB=52` | HARD VETO (BSL-2 Pathogen) — isolated outside anaerobic reactor |
| `son` | *Shewanella oneidensis* | `Pool_C` | `NEGATIVE_CONTROL_NO_DIET` | **`VETO_NEGATIVE_CONTROL_NO_DIET`** | `BSL-1` | `8` | `Ac Ks=12.30 mM; mu=0.280 h-1; Tmax=35.0 C` | Flavin-shuttle EET; experimentally proven NOT to perform DIET with methanogens (Holmes 2022) — retained in Pool C as negative control |
| `swo` | *Syntrophomonas wolfei* | `Pool_A` | `OXIDISER` | **`INCLUDED_POOL_A_KEEP`** | `BSL-1` | `0` | `T=25.0-40.0 C; pH=6.5-7.8; mu=0.009 h-1` | KEEP (Pool A Butyrate Syntroph) |

## Cross-Reference Addendum — Upgraded Step 2.4u (6-Step DIET Motif Protocol)

- **Zero pool or consortium changes:** Cross-checking `stages/02_capability/output/step04_upgraded_protocol/step02_upgraded_diet_capability_table.tsv` confirms **100% agreement** with Stage 4 `v2` pools (`2,659` consortia, `18` active GEMs).
- **`son` (*S. oneidensis* MR-1):** Confirmed **`REJECTED_EXPERIMENTAL_NEGATIVE_VETO`** (Holmes et al. 2022) — already isolated in `Pool_C`.
- **Active DIET donors (`gme, gsu, sat, dpr, sfu`):** All `5/5` remain **`confirmed_annotated`** (`s_annot = 0.75–1.00`) after rejecting `6` weak Foldseek hits (`DESPR_RS04265/06970`, `GMET_RS06025/08570`, `PA4371`, `RFER_RS14575`).
- **`pae` (`PA2481` recovery):** Remains isolated in `Pool_C` (`HARD_VETO_BSL2_PATHOGEN`).
- **`GMET_RS04655` (OmcZ):** Noted at `qcov = 0.54` (`candidate_needs_review` under `qcov ≥ 0.70`) because `8d9m` is the cleaved cryo-EM nanowire core.
