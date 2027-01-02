# Stage 3 — Step 3.2: VFDB Virulence Screen Summary (27 Genomes)

- **Generated (UTC):** `2026-12-31T07:23:23Z`
- **Database:** Official ABRicate VFDB (`35165` translated CDS proteins, table 11, SHA-256 `3fb6970286fde093...`)
- **Tool:** `diamond 2.2.9 blastp --sensitive` (`e ≤ 1e-10`; strict = `≥80%` id/qcov/scov, relaxed = `≥60%`)
- **Scope note:** Only **Step 3.2 (VFDB)** was executed per user request; Steps `3.1, 3.3–3.8` (`CARD`, `AMRFinderPlus`, `BacMet`, `geNomad`, `antiSMASH`, `QS`) remain skipped.

| Code | Name | Domain | Pool | Strict (`≥80/80`) | Relaxed (`≥60/60`) | Flag | Top Categories (Strict) |
|---|---|---|---|---:|---:|---|---|
| `cgt` | *Corynebacterium glutamicum* | `Bacteria` | `Pool_C` | **`15`** | `48` | `REVIEW_STRICT_VF_HITS` | Nutritional/Metabolic factor (VFC0272)(8); Adherence (VFC0001)(5); Others (VFC0346)(1) |
| `ckl` | *Clostridium kluyveri* | `Bacteria` | `Pool_A` | **`3`** | `20` | `REVIEW_STRICT_VF_HITS` | Nutritional/Metabolic factor (VFC0272)(2); Adherence (VFC0001)(1) |
| `dpr` | *Desulfobulbus propionicus* | `Bacteria` | `Pool_A` | **`0`** | `17` | `LOW_RELAXED_ONLY_HOUSEKEEPING_CHECK` | none |
| `dsy` | *Desulfitobacterium hafniense* | `Bacteria` | `Pool_A` | **`5`** | `24` | `REVIEW_STRICT_VF_HITS` | Nutritional/Metabolic factor (VFC0272)(5) |
| `gme` | *Geobacter metallireducens* | `Bacteria` | `Pool_A` | **`0`** | `21` | `LOW_RELAXED_ONLY_HOUSEKEEPING_CHECK` | none |
| `gsu` | *Geobacter sulfurreducens* | `Bacteria` | `Pool_A` | **`0`** | `21` | `LOW_RELAXED_ONLY_HOUSEKEEPING_CHECK` | none |
| `mac` | *Methanosarcina acetivorans* | `Archaea` | `Pool_A` | **`0`** | `2` | `LOW_RELAXED_ONLY_HOUSEKEEPING_CHECK` | none |
| `mba` | *Methanosarcina barkeri* | `Archaea` | `Pool_A` | **`0`** | `4` | `LOW_RELAXED_ONLY_HOUSEKEEPING_CHECK` | none |
| `mbg` | *Methanoculleus bourgensis* | `Archaea` | `Pool_A` | **`0`** | `0` | `CLEAN_NO_VFDB_HITS` | none |
| `mcj` | *Methanothrix soehngenii* | `Archaea` | `Pool_A` | **`0`** | `2` | `LOW_RELAXED_ONLY_HOUSEKEEPING_CHECK` | none |
| `metz` | *Methanothermobacter sp. MT-2* | `Archaea` | `Pool_B` | **`0`** | `1` | `LOW_RELAXED_ONLY_HOUSEKEEPING_CHECK` | none |
| `mfi` | *Methanobacterium formicicum* | `Archaea` | `Pool_A` | **`0`** | `3` | `LOW_RELAXED_ONLY_HOUSEKEEPING_CHECK` | none |
| `mhu` | *Methanospirillum hungatei* | `Archaea` | `Pool_A` | **`0`** | `3` | `LOW_RELAXED_ONLY_HOUSEKEEPING_CHECK` | none |
| `mma` | *Methanosarcina mazei* | `Archaea` | `Pool_A` | **`0`** | `2` | `LOW_RELAXED_ONLY_HOUSEKEEPING_CHECK` | none |
| `mmp` | *Methanococcus maripaludis* | `Archaea` | `Pool_A` | **`0`** | `0` | `CLEAN_NO_VFDB_HITS` | none |
| `mth` | *Methanothermobacter thermautotrophicus* | `Archaea` | `Pool_B` | **`0`** | `1` | `LOW_RELAXED_ONLY_HOUSEKEEPING_CHECK` | none |
| `mthr` | *Methanosarcina thermophila* | `Archaea` | `Pool_B` | **`0`** | `4` | `LOW_RELAXED_ONLY_HOUSEKEEPING_CHECK` | none |
| `mvc` | *Methanosarcina vacuolata* | `Archaea` | `Pool_A` | **`0`** | `5` | `LOW_RELAXED_ONLY_HOUSEKEEPING_CHECK` | none |
| `pae` | *Pseudomonas aeruginosa* | `Bacteria` | `Pool_C` | **`408`** | `461` | `HIGH_VIRULENCE_HUMAN_PATHOGEN_RISK` | Effector delivery system (VFC0086)(132); Nutritional/Metabolic factor (VFC0272)(71); Adherence (VFC0001)(62) |
| `ppu` | *Pseudomonas putida* | `Bacteria` | `Pool_C` | **`170`** | `239` | `HIGH_VIRULENCE_HUMAN_PATHOGEN_RISK` | Motility (VFC0204)(51); Effector delivery system (VFC0086)(49); Adherence (VFC0001)(22) |
| `pth` | *Pelotomaculum thermopropionicum* | `Bacteria` | `Pool_B` | **`0`** | `10` | `LOW_RELAXED_ONLY_HOUSEKEEPING_CHECK` | none |
| `rfr` | *Rhodoferax ferrireducens* | `Bacteria` | `EXCLUDED_TEMP_FAIL` | **`1`** | `39` | `REVIEW_STRICT_VF_HITS` | Enzyme (VFC0251)(1) |
| `sat` | *Syntrophus aciditrophicus* | `Bacteria` | `Pool_A` | **`0`** | `18` | `LOW_RELAXED_ONLY_HOUSEKEEPING_CHECK` | none |
| `sfu` | *Syntrophobacter fumaroxidans* | `Bacteria` | `Pool_A` | **`0`** | `13` | `LOW_RELAXED_ONLY_HOUSEKEEPING_CHECK` | none |
| `smar` | *Serratia marcescens* | `Bacteria` | `Pool_C` | **`52`** | `193` | `HIGH_VIRULENCE_HUMAN_PATHOGEN_RISK` | Motility (VFC0204)(26); Nutritional/Metabolic factor (VFC0272)(7); Immune modulation (VFC0258)(7) |
| `son` | *Shewanella oneidensis* | `Bacteria` | `EXCLUDED_SUBSTRATE` | **`8`** | `82` | `REVIEW_STRICT_VF_HITS` | Adherence (VFC0001)(3); Motility (VFC0204)(2); Regulation (VFC0301)(1) |
| `swo` | *Syntrophomonas wolfei* | `Bacteria` | `Pool_A` | **`0`** | `13` | `LOW_RELAXED_ONLY_HOUSEKEEPING_CHECK` | none |
