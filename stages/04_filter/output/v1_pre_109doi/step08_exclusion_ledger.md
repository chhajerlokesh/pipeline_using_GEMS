# Stage 4 — Step 4.8: Frozen Exclusion Ledger (27/27 Genomes)

- **Generated (UTC):** `2026-12-29T06:08:26Z`
- **Active `Pool_A` (`35 °C`):** `17` strains (`8` oxidisers × `9` methanogens → **`7164`** consortia)
- **Active `Pool_B` (`55 °C`):** `4` strains (`1` oxidiser × `3` methanogens → **`7`** consortia)
- **`Pool_C` (negative controls):** `4` strains (`cgt`, `pae`, `ppu`, `smar`)
- **Excluded on numbers:** **`rfr`** (`Tmax = 30.0 °C < 35.0 °C`), **`son`** (`NO/POOR` on all 4 Stage 0 donors; lactate/formate specialist + `Tmax=35 °C` edge)

| Code | Name | Pool | Role | Verdict | Deciding Number | Notes |
|---|---|---|---|---|---|---|
| `cgt` | *Corynebacterium glutamicum* | `Pool_C` | `EXCLUDED_OR_CONTROL` | **`EXCLUDED_TO_POOL_C`** | `O2=aerobic_preferred; T=25.0-37.0 C` | Aerobic or opportunistic pathogen; kept outside anaerobic reactor as negative control |
| `ckl` | *Clostridium kluyveri* | `Pool_A` | `OXIDISER` | **`INCLUDED_ACTIVE`** | `T=25.0-40.0 C (opt 37.0 C); pH=6.0-7.5 (opt 6.9)` | Meets O2, T, pH, and substrate criteria |
| `dpr` | *Desulfobulbus propionicus* | `Pool_A` | `OXIDISER` | **`INCLUDED_ACTIVE`** | `T=10.0-43.0 C (opt 39.0 C); pH=6.0-8.6 (opt 7.3)` | Meets O2, T, pH, and substrate criteria |
| `dsy` | *Desulfitobacterium hafniense* | `Pool_A` | `OXIDISER` | **`INCLUDED_ACTIVE`** | `T=20.0-45.0 C (opt 37.0 C); pH=6.5-7.8 (opt 7.1)` | G:M2/M3_full_vs_Lit:requires_external_EA |
| `gme` | *Geobacter metallireducens* | `Pool_A` | `OXIDISER` | **`INCLUDED_ACTIVE`** | `T=15.0-40.0 C (opt 30.0 C); pH=6.5-7.5 (opt 6.9)` | PASS_SUBOPTIMAL_COOL_OR_WARM |
| `gsu` | *Geobacter sulfurreducens* | `Pool_A` | `OXIDISER` | **`INCLUDED_ACTIVE`** | `T=25.0-35.0 C (opt 30.0 C); pH=6.0-8.1 (opt 6.9)` | PASS_UPPER_EDGE; G:M1_4/5_vs_Lit:NO_propionate |
| `mac` | *Methanosarcina acetivorans* | `Pool_A` | `METHANOGEN` | **`INCLUDED_ACTIVE`** | `T=20.0-45.0 C (opt 37.5 C); pH=6.0-8.0 (opt 6.8)` | FLAG_MODERATE_SALT_OPT |
| `mba` | *Methanosarcina barkeri* | `Pool_A` | `METHANOGEN` | **`INCLUDED_ACTIVE`** | `T=15.0-45.0 C (opt 36.0 C); pH=5.0-7.5 (opt 6.3)` | FLAG_PH_OPT_SHIFT_0.70; FLAG_MODERATE_SALT_OPT |
| `mbg` | *Methanoculleus bourgensis* | `Pool_A` | `METHANOGEN` | **`INCLUDED_ACTIVE`** | `T=25.0-50.0 C (opt 41.0 C); pH=6.2-8.0 (opt 7.3)` | PASS_SUBOPTIMAL_COOL_OR_WARM; M5_raw_4/4_is_biosynthetic_acs_ONLY |
| `mcj` | *Methanothrix soehngenii* | `Pool_A` | `METHANOGEN` | **`INCLUDED_ACTIVE`** | `T=25.0-45.0 C (opt 37.0 C); pH=6.8-8.3 (opt 7.6)` | FLAG_PH_OPT_SHIFT_0.60; FLAG_FRESHWATER_SALT_SENSITIVE |
| `metz` | *Methanothermobacter sp. MT-2* | `Pool_B` | `METHANOGEN` | **`INCLUDED_ACTIVE`** | `T=40.0-75.0 C (opt 60.0 C); pH=6.8-7.8 (opt 7.3)` | PASS_SUBOPTIMAL_COOL; M5_raw_4/4_is_biosynthetic_acs_ONLY |
| `mfi` | *Methanobacterium formicicum* | `Pool_A` | `METHANOGEN` | **`INCLUDED_ACTIVE`** | `T=28.0-45.0 C (opt 37.5 C); pH=6.5-8.6 (opt 7.6)` | FLAG_PH_OPT_SHIFT_0.60; M5_raw_4/4_is_biosynthetic_acs_ONLY |
| `mhu` | *Methanospirillum hungatei* | `Pool_A` | `METHANOGEN` | **`INCLUDED_ACTIVE`** | `T=20.0-45.0 C (opt 37.0 C); pH=5.5-7.5 (opt 7.1)` | M5_raw_4/4_is_biosynthetic_acs_ONLY |
| `mma` | *Methanosarcina mazei* | `Pool_A` | `METHANOGEN` | **`INCLUDED_ACTIVE`** | `T=10.0-45.0 C (opt 35.0 C); pH=6.0-8.3 (opt 7.0)` | Meets O2, T, pH, and substrate criteria |
| `mmp` | *Methanococcus maripaludis* | `Pool_A` | `METHANOGEN` | **`INCLUDED_ACTIVE`** | `T=20.0-45.0 C (opt 38.0 C); pH=6.0-8.0 (opt 7.0)` | FLAG_MARINE_NACL_REQUIRED; M5_raw_4/4_is_biosynthetic_acs_ONLY |
| `mth` | *Methanothermobacter thermautotrophicus* | `Pool_B` | `METHANOGEN` | **`INCLUDED_ACTIVE`** | `T=40.0-75.0 C (opt 65.0 C); pH=6.0-8.7 (opt 7.4)` | PASS_SUBOPTIMAL_COOL; M5_raw_4/4_is_biosynthetic_acs_ONLY |
| `mthr` | *Methanosarcina thermophila* | `Pool_B` | `METHANOGEN` | **`INCLUDED_ACTIVE`** | `T=30.0-55.0 C (opt 52.5 C); pH=6.0-8.0 (opt 6.8)` | PASS_SPANS_BOTH_ASSIGNED_NEAREST_OPT |
| `mvc` | *Methanosarcina vacuolata* | `Pool_A` | `METHANOGEN` | **`INCLUDED_ACTIVE`** | `T=18.0-42.0 C (opt 35.0 C); pH=6.0-8.0 (opt 6.9)` | Meets O2, T, pH, and substrate criteria |
| `pae` | *Pseudomonas aeruginosa* | `Pool_C` | `EXCLUDED_OR_CONTROL` | **`EXCLUDED_TO_POOL_C`** | `O2=facultative_pathogen; T=4.0-42.0 C` | Aerobic or opportunistic pathogen; kept outside anaerobic reactor as negative control |
| `ppu` | *Pseudomonas putida* | `Pool_C` | `EXCLUDED_OR_CONTROL` | **`EXCLUDED_TO_POOL_C`** | `O2=obligate_aerobe; T=20.0-37.0 C` | Aerobic or opportunistic pathogen; kept outside anaerobic reactor as negative control |
| `pth` | *Pelotomaculum thermopropionicum* | `Pool_B` | `OXIDISER` | **`INCLUDED_ACTIVE`** | `T=45.0-65.0 C (opt 55.0 C); pH=6.5-8.0 (opt 7.0)` | Meets O2, T, pH, and substrate criteria |
| `rfr` | *Rhodoferax ferrireducens* | `EXCLUDED_TEMP_FAIL` | `EXCLUDED_OR_CONTROL` | **`EXCLUDED_TEMP_CEILING`** | `Tmax=30.0 C < 35.0 C (opt 25.0 C)` | Fails Pool A 35 C set-point; retained for optional 30 C sensitivity |
| `sat` | *Syntrophus aciditrophicus* | `Pool_A` | `OXIDISER` | **`INCLUDED_ACTIVE`** | `T=25.0-40.0 C (opt 35.0 C); pH=6.5-7.8 (opt 7.1)` | Lit:YES_butyrate_vs_G:M2_2/5_annotation_gap |
| `sfu` | *Syntrophobacter fumaroxidans* | `Pool_A` | `OXIDISER` | **`INCLUDED_ACTIVE`** | `T=20.0-40.0 C (opt 37.0 C); pH=6.0-8.0 (opt 7.0)` | Meets O2, T, pH, and substrate criteria |
| `smar` | *Serratia marcescens* | `Pool_C` | `EXCLUDED_OR_CONTROL` | **`EXCLUDED_TO_POOL_C`** | `O2=facultative_pathogen; T=10.0-37.0 C` | Aerobic or opportunistic pathogen; kept outside anaerobic reactor as negative control |
| `son` | *Shewanella oneidensis* | `EXCLUDED_SUBSTRATE` | `EXCLUDED_OR_CONTROL` | **`EXCLUDED_NO_STAGE0_DONOR`** | `Tmax=35.0 C; lit prop/but/etoh/acet = NO/POOR` | Prefers lactate/formate rather than Stage 0 propionate/butyrate/ethanol/acetate (note: add lactate to re-include) |
| `swo` | *Syntrophomonas wolfei* | `Pool_A` | `OXIDISER` | **`INCLUDED_ACTIVE`** | `T=25.0-40.0 C (opt 36.0 C); pH=6.5-7.8 (opt 7.2)` | Meets O2, T, pH, and substrate criteria |
