# DIET-SynCom Pipeline — Limitations & Resolution Tracker

Tracks real data issues, methodological limitations, and open caveats for every completed step, along with whether each limitation is solvable in a later step.

**Status legend:**
- **Yes** — directly resolved by a scheduled downstream step.
- **Partially** — improved or mitigated later, with a remaining caveat to document.
- **No (by design)** — inherent to the modelling framework or biological scope; cannot be eliminated in silico.
- **Minor** — formatting/housekeeping inconsistency; easy to clean up anytime.

---

## Stage 0 — Step 0.1: Reaction & Enzyme Inventory

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 0.1-1 | Typo `1.17.19` in workbook `Sheet1` row 38 (`Formate dehydrogenase - N`) instead of `1.17.1.9` | **RESOLVED** | Step 0.3 | Verified against KEGG and corrected to `1.17.1.9` (`K00122;K00123;K00126;K22515`). Raw file kept verbatim. |
| 0.1-2 | Unverified / potentially transferred or legacy EC numbers (e.g., `1.2.99.2`, `1.2.99.5`, `1.2.99.6`, `1.2.1.2`) | **RESOLVED (KEGG)** | Step 0.3 | Updated `1.10.2.2 -> 7.1.1.8`, `1.2.1.2 -> 1.17.1.9`, `1.2.99.2 -> 1.2.7.4`, `1.2.99.5 -> 1.2.7.12`; caught `1.2.99.6` as mislabeled (`carboxylate reductase`, 0 KOs). |
| 0.1-3 | Duplicate EC entries in workbook: `2.5.1.9` (rows 24 & 25) and `2.3.1.184` (rows 29 & 30) | **RESOLVED** | Step 0.3 | Merged into single unique entries in `step03_enzyme_ec_ko_mapping.tsv` (59 unique rows). |
| 0.1-4 | 12 no-EC / ambiguous / protein-family entries in `Enzyme list.txt` (e.g., `Acetate decarboxylation enzymes`, `FDH1`, `Hox`, `Ech`, `Ehb`, *c*-type cytochromes, cytochrome *b*:quinone oxidoreductase, iron-sulfur oxidoreductase, cytoplasmic fumarate reductase, `EtfA/EtfB`, periplasmic/membrane FDH) | **Partially** | Step 0.3, Stage 2.4 & Stage 3.6 | Specific enzymes mapped directly to KO IDs in Step 0.3; protein families without EC numbers (pili, cytochromes, etc.) screened by HMM/BLAST/CxxCH motif scans in Stage 2.4. Generic labels still depend on manual curation. |
| 0.1-5 | Acetoclastic methanogenesis (`M5`) has no dedicated section in either raw file; PDF-added enzymes (`6.2.1.1`, `7.2.1.4`, `1.8.98.1`) are absent from raw files | **RESOLVED** | Step 0.4 | Assembled explicitly as locked module `M5` (with PDF `†` additions included and verified in Step 0.3). |
| 0.1-6 | Quorum sensing (`M7`, `2.3.1.184`) appears only in workbook, missing from `Enzyme list.txt` | **RESOLVED (Stage 0)** | Step 0.4 & Stage 3.6 | Locked as regulatory module `M7`; receptors (LuxR-type) and degraders (lactonase/acylase) still to be added in Stage 3.6. |
| 0.1-7 | Riboflavin biosynthesis rows (`3.5.4.25`, `2.5.1.9`) sit inside Ethanol/Acetate Oxidation in the workbook | **RESOLVED** | Step 0.5 | Marked `optional_not_in_Rm` (`M3_OPT_01`, `M3_OPT_02`), excluded from `|R_M3| = 5`. |
| 0.1-8 | Placement mismatch: `2.3.1.8 / 2.7.2.1` listed as alternative in Butyrate (`M2`) in workbook vs. §3 Ethanol/Acetate (`M3`) in `Enzyme list.txt` | **RESOLVED** | Step 0.5 | Encoded explicitly as `OR` alternative in `M2_01`, required core in `M3_05`, and `OR` alternative in `M5_01`. |
| 0.1-9 | Step 0.1 outputs are `.csv` while Step 0.2 switched to `.tsv` (PDF `†TSV` convention) | **Minor** | Anytime | Cosmetic only; Python quotes CSV fields cleanly. Can convert to `.tsv` if desired for consistency. |

---

## Stage 0 — Step 0.2: Balanced Reaction Equations

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 0.2-1 | `M6b` (DIET) only includes the **ethanol** donor half-reaction (`CH3CH2OH + H2O -> CH3COO- + 5 H+ + 4 e-`), not propionate, butyrate, or acetate donor half-reactions | **Yes** | Stage 8 (or before) | Add balanced donor half-reactions for any non-ethanol donor tested under DIET in Stage 8 (note: FBA still models DIET via an assumed electron-uptake capacity, which remains a design caveat). |
| 0.2-2 | Module-level net equations only — omit intermediate enzyme-catalyzed reactions, cofactors (`F420`, `CoM/CoB`, methanofuran, methanopterin, ferredoxin), and ATP / ion-gradient conservation | **Yes** | Stage 5 (5.4) & Stage 6 | Genome-scale metabolic models (SBML) include individual reactions, cofactors, and energy-conserving steps; checked for mass/charge balance and zero ATP cycles in Gate 1. |
| 0.2-3 | `ΔG°′` values are textbook placeholders from the PDF table (and `n/a` for `M6b` half-reactions and net reaction) | **Yes** | Stage 8 (8.4) | Recomputed at actual reactor conditions (pH ~7.0, 308 K / 328 K, ionic strength, metabolite levels, dissolved H₂) using `equilibrator-api`. *(Note: temperature correction accuracy at 328 K must still be stated as an uncertainty.)* |
| 0.2-4 | Aqueous `HCO3-` / `H+` representation only — no gas-phase `CO2(g)`/`CH4(g)`/`H2(g)` or liquid–gas mass-transfer equilibrium | **Yes** | Stage 8 (8.4) & Stage 11 (11.2) | Dissolved concentrations derived via Henry's law in Stage 8 and coupled dynamically via `kLa * (C* - C_L)` in Stage 11. |
| 0.2-5 | Balanced reaction table is not yet linked to verified EC numbers and KO IDs | **RESOLVED** | Step 0.4 | Merged into `step04_locked_modules.tsv` (`11/11` reactions, `43/43` verified current ECs, full KO pools). |
| 0.2-6 | `M7` (quorum sensing) has no stoichiometric balance equation | **No (by design)** | n/a | Regulatory signalling is not a bulk carbon/electron flux reaction; analyzed via gene presence (Stage 2) and producer/receiver/degrader cross-talk (Stage 3.6–3.7). |
| 0.2-7 | Standard stoichiometry ignores biomass synthesis (assumes 100% catabolic conversion, e.g., Buswell yields) | **Yes** | Stage 5–9 & Stage 11 | Genome-scale biomass reactions inside FBA / SteadyCom / dFBA divert carbon and electrons into growth; actual CH₄ yields will be lower than Buswell ceilings. |

---

## Stage 0 — Step 0.3: EC Number & KO ID Verification (KEGG Live + Cached)

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 0.3-1 | `1.2.99.6` (listed in raw files for **Formate hydrogenlyase** as `1.2.1.2 + 1.2.99.6`) is actually `carboxylate reductase; aldehyde:(acceptor) oxidoreductase` with **0 KO IDs** in KEGG | **RESOLVED** | Step 0.5 | Excluded from all marker sets; `M6a_03` (FHL) encoded as `fdh + hydrogenase` (confirmed by KEGG + MetaCyc 30.1). |
| 0.3-2 | `1.3.1.109` (bifurcating butyryl-CoA dehydrogenase / Etf-Bcd complex) is active in KEGG but has **0 KO IDs** directly attached to the EC entry | **RESOLVED (Stage 0)** | Step 0.5 & Stage 2.3 | Retained as `OR` alternative in `M2_03`/`M2_04` mapped to subunit KOs `K00248 + K03521 + K03522`; verify operon synteny in Stage 2.3. |
| 0.3-3 | 13 de-duplicated enzyme entries have **no EC number** (`NO_EC_RESOLVE_KO_OR_STAGE_2.4_HMM` — e.g., `Hox`, `Ech`, `Ehb`, *c*-type cytochromes, `FDH1`, periplasmic/membrane FDH, cytoplasmic fumarate reductase, generic `Acetate decarboxylation enzymes`) | **Partially** | Step 0.5 & Stage 2.3–2.4 | Known complexes (`EtfA/EtfB`, etc.) mapped directly to KO IDs in Step 0.5 / Stage 2.3; non-EC protein families (multiheme cytochromes, pili, iron-sulfur oxidoreductase) screened by HMM / BLAST / CxxCH motif scans in Stage 2.4. |
| 0.3-4 | **MetaCyc** cross-check (public `websvc.biocyc.org` API, MetaCyc PGDB `30.1`) | **RESOLVED** | Step 0.3 | Queried all 49 ECs (cached in `raw-data/metacyc_cache/`); **49/49 agree with KEGG** (`44 AGREE_ACTIVE` + `5 AGREE_TRANSFER_OR_TYPO`; `2.7.2.1` verified via `getxml?id=META:ACETATEKIN-RXN` multi-EC slot). Both databases confirm `1.2.99.6` is aldehyde/carboxylate reductase (NOT FHL). |
| 0.3-5 | Broad ECs return multiple KO IDs (some subunits, some non-specific isoenzymes) | **Yes** | Step 0.5 & Stage 2.3 | Curate exact marker KO subset per module `R_m` before running KofamScan in Stage 2. |

---

## Stage 0 — Step 0.4: Lock Fixed Module IDs (`M1`–`M7`)

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 0.4-1 | `kegg_ko_pool_from_ecs` in `step04_locked_modules.tsv` contains the **broad union** of all KOs linked to each EC (includes extra isoenzymes/subunits) | **Yes** | Step 0.5 & Stage 2.3 | Curate exact required/alternative marker sets `R_m` (`AND`/`OR` rules) before running KofamScan. |
| 0.4-2 | Optional riboflavin ECs (`3.5.4.25`, `2.5.1.9`) sit in `M3`'s `optional_ecs` column rather than required markers | **RESOLVED** | Step 0.5 | Marked `optional_not_in_Rm` (`M3_OPT_01`, `M3_OPT_02`), excluded from `|R_M3|`. |
| 0.4-3 | Six shared ECs appear in multiple modules (`1.2.7.4`, `2.3.1.169`, `2.3.1.8`, `2.7.2.1`, `2.8.4.1`, `7.2.1.4`) | **No (by design)** | n/a | Reflects real many-to-many biochemistry (e.g., Wood–Ljungdahl & methanogenesis core shared between `M3`/`M4`/`M5`); Step 0.5 & Stage 2 must evaluate each module's full marker set `R_m`. |

---

## Stage 0 — Step 0.5: Marker Sets (`R_m`)

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 0.5-1 | `M6a` has `|R_m| = 3`, so `2/3 = 0.6667` falls **0.0003 below** the strict `0.67` partial-carrier cutoff (`0.67` requires `3/3`!) | **Yes (policy choice)** | Stage 2.7–2.8 | Keep strict `0.67` unrounded per PDF rule *or* explicitly record `M6a` as `full (3/3)` vs `partial (2/3, 0.667)` before running Stage 2. |
| 0.5-2 | EC `1.8.98.1` maps to `HdrDE` (`K08264/K08265`) in KEGG, while PDF p. 8 also lists soluble `HdrABC` (`K03388–K03390`) | **Yes** | Stage 2.3 | Check both `HdrDE` and `HdrABC` KOs in Stage 2.3 so obligate hydrogenotrophs aren't falsely missed on `M4_08`. |
| 0.5-3 | Broad ECs in `kegg_kos_from_verified_ecs` (`1.1.1.1` = 11 KOs, `7.1.1.2` = 48 KOs, `6.4.1.3` = 12 KOs, `2.3.1.184` = 11 KOs) still include multiple subunits/isoenzymes | **Yes** | Stage 2.3 | Confirm exact KofamScan KO subset (single-subunit vs full-complex rule) before scoring the 27 genomes. |
| 0.5-4 | `M6b_04` (multiheme cytochromes, PilA/e-pili, outer-surface cytochromes, Fe-S oxidoreductase) has no EC number; generic `M6b_01`–`M6b_03` are necessary, not sufficient | **Partially** | Stage 2.4 & Stage 10 | Mandatory CxxCH motif scan, PilA HMM/length/aromatic check, and optional AlphaFold/Foldseek check in Stage 10. Conductivity still requires bench validation (Measurement #5). |

---

## Stage 0 — Step 0.6: Verbatim Membership Rule Header

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 0.6-1 | Downstream CSV readers must ignore leading `#` comment lines when parsing `step06_module_table_with_rule_header.csv` | **Minor** | Stage 2 / Stage 9 scripts | Read with `comment="#"` (or use `step04_locked_modules.tsv` / `step05_marker_sets.tsv` directly in code). |

---

## Stage 0 — Step 0.7: Transfer Scenarios (`MIET` & `DIET`)

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 0.7-1 | DIET cannot be represented mechanistically in flux balance; enters via an assumed electron-uptake capacity bound (mmol e⁻/gDW/h) | **No (by design)** | Stage 9.4 & Stage 12 | Report the **capacity threshold where DIET overtakes MIET** (not a verdict) and verify experimentally via bench Measurement #5. |
| 0.7-2 | Non-ethanol DIET donor half-reactions (propionate, butyrate, acetate) are not yet written | **Yes** | Before Stage 8 | Add balanced donor half-reactions if testing DIET for non-ethanol substrates in Stage 8. |

---

## Stage 0 Status: **COMPLETE (7 / 7 steps PASS)**

---

## Stage 1 — Step 1.1: Genome Inventory & Exact Assembly Statistics

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 1.1-1 | `mcj` name mismatch: KEGG list says `Methanothrix soehngenii` vs FASTA header `Methanosaeta concilii GP-6` | **RESOLVED** | Step 1.4 & 1.7 | Settled via NCBI+GTDB: `Methanosaeta concilii GP-6` is a heterotypic synonym of **`Methanothrix soehngenii`**. |
| 1.1-2 | Typos in `Micro - organisms with KEGG Code.txt`: `Methanosarcina thermophile` (`mthr`), `Rhodoferax ferriducens` (`rfr`), `Clostridium Kluyveri` (`ckl`), plus file code `refr_genome.fna` vs `rfr` | **RESOLVED** | Step 1.7 | Reconciled in `step07_master_genome_inventory.tsv` (27 unique codes & names). |
| 1.1-3 | Minor IUPAC ambiguous bases (non-ACGT, non-N): `son` (8 bases), `mthr` (2 bases) | **Minor** | Stage 2 | Normal in NCBI complete genomes; verify Bakta/Prodigal handle them cleanly. |
| 1.1-4 | Used stdlib Python instead of `seqkit stats` (`seqkit` not installed locally) | **RESOLVED** | Step 1.2 | Cross-checked all 189 numeric metrics against official QUAST `5.3.0`: **0 mismatches**. |

---

## Stage 1 — Step 1.2: Assembly Quality (QUAST `5.3.0`)

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 1.2-1 | Run reference-free (no `-r` reference genome), so misassembly/genome-fraction metrics are not computed | **No (by design)** | n/a | Standard QC for known complete genomes; completeness & contamination checked in Step 1.3 (CheckM2) and identity checked in Step 1.4–1.5. |
| 1.2-2 | `--no-plots --no-icarus --no-krona` and default (no `--gene-finding`) skipped PNG plots and QUAST gene counts | **Minor** | Step 1.3 & Stage 2 | `report.html` + full TSV saved; coding sequences predicted in Step 1.3 (Prodigal) and Stage 2 (Bakta/Prodigal). |
| 1.2-3 | QUAST `5.3.0` emitted harmless Python `3.13` regex `SyntaxWarning`s on stderr (`\w`, `\d`) | **Minor** | n/a | Cosmetic upstream warning; exit code `0`, `0` QUAST warnings/errors, exact match to Step 1.1. |
| 1.2-4 | QUAST counts non-ACGT ambiguous bases in `# N's per 100 kbp` (`mthr = 0.06`, `son = 0.16`) | **No (by design)** | Documented | Matches Step 1.1 exact counts (`mthr = 2`, `son = 8`; `0` literal `N` bases across all 27 genomes). |

---

## Stage 1 — Step 1.3: Completeness & Contamination (CheckM2 `1.1.0`)

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 1.3-1 | `sfu_genome` (*Syntrophobacter fumaroxidans*) scored **4.99%** contamination (0.01% under `<5.0%` bar) using `Gradient Boost (General Model)` | **RESOLVED (verified)** | Step 1.4 | GTDB's own published CheckM2 score for official type strain `GCF_000014965.1` is **`99.15% / 4.92%` (`General` model)** — confirms local run and rules out container error. |
| 1.3-2 | Biocontainer `checkm2:1.1.0--pyhdfd78af_3` logged `sklearn 1.9.1 vs 1.6.1` `InconsistentVersionWarning` (`MinMaxScaler`) | **RESOLVED (verified)** | Step 1.4 | All 27 local CheckM2 scores match GTDB published CheckM2 scores closely (e.g., `mba` 99.88/0.94 vs 99.88/0.94; `sfu` 99.15/4.99 vs 99.15/4.92). |
| 1.3-3 | Slow runtime (~30 min) under `amd64` Docker emulation with `--threads 2 --lowmem` | **Minor** | Future runs | CheckM2 DB (`databases/checkm2/`, MD5 verified) is cached locally; no re-download needed. Native `arm64` or Galaxy runs faster if ever re-run. |

---

## Stage 1 — Step 1.4: Taxonomy & Domain Placement (NCBI E-utilities + GTDB REST API)

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 1.4-1 | Accession-based lookup via NCBI E-utilities + GTDB REST API (exact `0 bp` match on all 27/27 deposits) rather than sequence-based `gtdbtk classify_wf` (~100+ GB DB) | **Partially** | Optional Galaxy | Full sequence-based `gtdbtk classify_wf` on Galaxy/KBase can be run anytime and dropped into `stages/01_genomes/raw-data/` for secondary confirmation. |
| 1.4-2 | GTDB `/metadata/version` returned empty/404, so exact GTDB release tag was logged as `unknown` in `step04_gtdb_api_audit.txt` | **Minor** | Optional | API query timestamp (`UTC`) and all raw JSON responses are cached in `raw-data/gtdb_ncbi_cache/` for exact replay. |
| 1.4-3 | GTDB reclassifies **`ppu`** (KT2440) as `s__Aquipseudomonas alloputida`, **`smar`** (SM39) as `s__Serratia sarumanii`, and splits **`ckl`** into `s__Clostridium_B kluyveri` | **No (by design)** | Documented | Standard NCBI/literature names kept in `canonical_organism_name`; GTDB taxonomy preserved alongside in `gtdb_species` & `gtdb_taxonomy`. |

---

## Stage 1 — Step 1.5: Average Nucleotide Identity (FastANI `1.34`)

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 1.5-1 | FastANI Docker alignment was run on the **5 non-representative** genomes (`mfi`, `mth`, `pae`, `ppu`, `smar`) plus **`metz` vs `mth`** (`6` pairs); the other **21** genomes are already the GTDB species representative itself (`100%` self-rep) | **No (by design)** | Documented | Comparing a type-strain representative against itself gives `100%`; `swo` is `is_rep=True` + NCBI type material. All 5 non-reps scored **`98.41%–99.96%`**. |
| 1.5-2 | **`ppu`** (`99.70%`) and **`smar`** (`98.64%`) were compared against their **GTDB species representatives** (`s__Aquipseudomonas alloputida`, `s__Serratia sarumanii`), **not** legacy NCBI *P. putida* / *S. marcescens* type strains | **Yes (optional)** | Optional check | Reflects modern GTDB species clusters; if citing traditional names in Stage 12, mention GTDB reclassification explicitly. |
| 1.5-3 | **`metz`** vs `mth` returned `NA_BELOW_80` (FastANI does not output numerical ANI below `~80%`) | **Yes (optional)** | Step 1.6 (TYGS) | Confirms `metz` is clearly distinct from *M. thermautotrophicus* (`<80%` ANI); flagged for TYGS dDDH. |

---

## Stage 1 — Step 1.6: Digital DNA–DNA Hybridisation (TYGS)

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 1.6-1 | **TYGS web check not yet executed** for **`metz`** (*Methanothermobacter* sp. MT-2, unnamed GTDB cluster `s__Methanothermobacter_A sp003584625`) | **Yes (optional)** | Manual web (`tygs.dsmz.de`) | Listed honestly in `step06_tygs_candidates.tsv` (`PENDING_TYGS_WEB`); no dDDH value fabricated. Upload `metz_genome.fna` if a formal species boundary is needed. |

---

## Stage 1 — Step 1.7: Reconciled Master Genome Inventory

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 1.7-1 | Mixed nomenclature policy: `mcj` uses GTDB/NCBI *Methanothrix soehngenii*, whereas `ppu`/`smar`/`ckl` keep traditional NCBI/literature binomials with GTDB names in `gtdb_species` | **No (by design)** | Documented | Both names (`canonical_organism_name` and `gtdb_species`) sit side by side in `step07_master_genome_inventory.tsv` for transparency. |
| 1.7-2 | Local `.fna` files remain gitignored (`raw-data/genome_data/` and `stages/01_genomes/raw-data/genome_data/`), so Git clones rely on `SHA256SUMS.txt` / NCBI accessions to re-fetch | **No (by design)** | Documented | All 27 exact NCBI assembly accessions (`GCF_`/`GCA_`) and SHA-256 checksums are tracked in Git. |
| 1.7-3 | `sfu` (`4.99%` contam) and `metz` (unnamed species, `PENDING_TYGS_WEB`) are carried forward with flags rather than dropped | **Yes** | Stages 2, 4, 12 | Both are complete 1-contig assemblies (`sfu` is the official type strain, confirmed by GTDB CheckM2 `4.92%`); flags remain visible in downstream tables. |

---

## Stage 1 Status: **COMPLETE (7 / 7 steps logged; `metz` flagged for optional TYGS)**

---

## Stage 2 — Step 2.1: Genome Annotation (NCBI PGAP + Prodigal)

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 2.1-1 | Used official **NCBI PGAP / GenBank** annotations (26 RefSeq PGAP + 1 GenBank `metz`) instead of running **Bakta** locally (~30–40 GB bacteria-centred DB) | **Partially** | Optional Bakta Web | NCBI PGAP natively handles both Bacteria and Archaea (low hypothetical % across nearly all strains); Bakta Web can be run optionally for any bacterial genome. |
| 2.1-2 | **`pae`** (`40.5%`), **`pth`** (`31.3%`), and **`metz`** (`30.4%`) have higher hypothetical-protein fractions in PGAP | **Partially** | Step 2.4–2.6 & Stage 10 | Functional KOs (Step 2.2), motif scans (Step 2.4), and optional ColabFold/Foldseek (Steps 2.5–2.6 / Stage 10) recover electron-transfer candidates from hypotheticals. |
| 2.1-3 | PGAP vs. Prodigal CDS comparison for the **12 Archaea** shows Prodigal calls slightly more short ORFs (e.g., `mac` −257, `mba` −244, `mcj` −160, `mvc` −150, `mma` −151) | **Yes** | Step 2.7 (or KofamScan) | Both `.faa` sets are saved side by side; verify marker completeness on the 12 archaea in Step 2.7–2.8. |

---

## Stage 2 — Step 2.2: Whole-Genome KO Assignment (`KEGG link/ko` Mapper)

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 2.2-1 | Used `https://rest.kegg.jp/link/ko/<org>` (50,468 gene→KO pairs) instead of local **KofamScan `exec_annotation`** (`-f detail-tsv` HMM bitscores/E-values) because `profiles.tar.gz` (1.57 GB) downloaded at only `~237 KB/s` (~2 h) | **Yes (optional)** | KofamKOALA web / local KofamScan | `ko_list` (28,560 entries) is already cached in `databases/kofamscan/`; run KofamKOALA web (`genome.jp/tools/kofamkoala/`) or local KofamScan later if HMM bitscores are required. |
| 2.2-2 | **6 genomes are same-species, DIFFERENT strains in KEGG** vs. our local FASTAs: `dsy` (Y51 vs DCB-2), `mfi` (DSM1535 vs Mb9), `mmp` (S2 vs DSM 2067), `mma` (Go1 vs S-6), `mba` (Fusaro vs MS), `cgt` (R vs ATCC 13032) | **Yes** | KofamKOALA web / PGAP check | Explicitly flagged as `SAME_SPECIES_DIFF_STRAIN` in `step02_ko_summary.tsv`; cross-check their marker hits against **exact local PGAP `.faa`/`.gff3`** and/or run KofamKOALA on those 6 before finalizing carrier sets `C_m` (especially `mba`, `mma`, `mfi`, `mmp`). |
| 2.2-3 | Locus-tag prefixes in KEGG `link/ko` use KEGG's locus naming (may differ from newer RefSeq `RS_` tags in `step01_annotations/pgap/`) | **Minor** | Step 2.7 | Preserve KEGG locus tags cleanly alongside PGAP `old_locus_tag` cross-references where needed. |

---

## Stage 2 — Step 2.3: Confirmed KEGG KO Dictionary

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 2.3-1 | Subtle subunit naming differences caught between PDF starting table (pp. 7–8) and current KEGG: `K00194–K00197` (`cdhD/B/cooF/cdhE`), `K00442` (`frhD`, not `frhB`), `K03388–K03390` (`hdrA2/B2/C2`, EC `1.8.7.3/1.8.98.4–6`), `K06281–K06282` (`hyaB/hyaA`, EC `1.12.99.6`) | **RESOLVED** | Step 2.3 | Exact live KEGG symbols & definitions saved in `step03_confirmed_marker_kos.tsv` (`220/220` confirmed). |
| 2.3-2 | Multi-word KEGG `/find/ko/` searches returned `0` hits in script (single-word follow-up confirmed `K14110` `ehbA`, `K18005` `hoxF`, `K07782` `sdiA` LuxR) | **Yes** | Stage 2.7 & Stage 3.6 | Use targeted single-word KO lookups or dedicated HMMs for QS receptors (LuxR) and degraders (lactonase/acylase) in Stage 3.6. |

---

## Stage 2 — Step 2.4: Electron-Transfer & Motif Screens

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 2.4-1 | Motif counts (`CxxCH`) and aromatic PilA rules (`40–160 aa`, `F+W+Y ≥ 9%`) identify **candidate** proteins only — they do **not** prove electrical conductivity | **No (by design)** | Stage 10 & Stage 12 (#5) | Optional ColabFold/Foldseek (Stage 10) checks fold plausibility only; real conductivity requires bench Measurement #5. |
| 2.4-2 | Annotation keyword patterns (`outer_surface_cytochrome`, `pila_aromatic_candidates`) produce minor false positives (e.g., `1` outer-cyt keyword match in some methanogens from generic text, and short aromatic prepilin-motif matches in `mhu`/`pae`/`ppu`/`smar`) | **Yes** | Step 2.7 & Stage 10 | Manually inspect `electron_transfer_screen_all_hits.tsv` and `pila_aromatic_candidates.tsv`, and require `multiheme CxxCH ≥ 5` / KO / Foldseek confirmation for DIET calls. |
| 2.4-3 | Dedicated external HMM profiles (e.g., curated PilA / OmcS / cytochrome HMMs) and BLASTp against known conductive proteins were not yet run | **Yes (optional)** | Step 2.5–2.6 / Stage 10 | `30` hypothetical proteins with `CxxCH ≥ 2` and `41` PilA candidates are already extracted with locus tags ready for HMM/ColabFold/Foldseek refinement. |

---

## Stage 2 Status: **Steps 2.1–2.4 COMPLETE (`2.5–2.8` pending)**

Next steps to append: **Steps 2.5–2.6 (optional ColabFold/Foldseek)** and **Steps 2.7–2.8 (strain × module capability matrix, carrier sets `C_m`, Stop-check A)** *(pending)*.
