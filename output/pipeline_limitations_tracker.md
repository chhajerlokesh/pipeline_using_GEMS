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
| 0.5-1 | `M6a` has `|R_m| = 3`, so `2/3 = 0.6667` falls **0.0033 below** the strict `0.67` partial-carrier cutoff (`0.67` requires `3/3`!) | **RESOLVED (policy enforced)** | Step 2.8 | Strict `0.67` enforced with zero rounding up. In practice, **`0` strains scored `2/3`** on `M6a` (21 scored `3/3`, 6 scored `1/3`). |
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
| 2.1-3 | PGAP vs. Prodigal CDS comparison for the **12 Archaea** shows Prodigal calls slightly more short ORFs (e.g., `mac` −257, `mba` −244, `mcj` −160, `mvc` −150, `mma` −151) | **RESOLVED (verified)** | Deep audit (`stage02_deep_verify.py`) | Real `DIAMOND` alignment against `M4`/`M5` reference markers confirmed **identical marker recovery on all 12/12 Archaea** (`step01_pgap_vs_prodigal_archaea_markers.tsv`: 0 missing only in one). PGAP retained cleanly per PDF p. 7. |

---

## Stage 2 — Step 2.2: Whole-Genome KO Assignment (`KEGG link/ko` Mapper)

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 2.2-1 | Used `https://rest.kegg.jp/link/ko/<org>` (50,468 gene→KO pairs) instead of local **KofamScan `exec_annotation`** (`-f detail-tsv` HMM bitscores) because `profiles.tar.gz` (`1.57 GB`) crawled at `16–263 KB/s` (~1.7 h+) | **RESOLVED (DIAMOND scores)** | `marker_quantitative_scores.tsv` | Exported **1,052 best-per-marker quantitative `DIAMOND 2.2.9` scores** (`pident`, `qcovhsp`, `scovhsp`, `evalue`, `bitscore`) across all 27 strains. `ko_list` cached locally for optional KofamScan later. |
| 2.2-2 | **6 genomes are same-species, DIFFERENT strains in KEGG** vs. our local FASTAs: `dsy`, `mfi`, `mmp`, `mma`, `mba`, `cgt` | **RESOLVED (verified + checklist)** | `stage02_resolve_priority_issues.py` | Audited all **210** `(6×35)` marker rows against actual local PGAP `.faa`/`.gff3`: **`195/210 (92.9%)` exact agree** (`120` both present + `75` both absent); `7` `KEGG_ONLY` & `8` `POTENTIAL_DIFF_STRAIN_MISS` logged in `step02_diff_strain_full_marker_audit.tsv`. Ready-to-upload KofamKOALA checklist saved in `step02_kofamkoala_6_strains_checklist.md`. |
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
| 2.4-3 | Dedicated external HMM profiles (e.g., curated PilA / OmcS / cytochrome HMMs) | **Partially (DIAMOND done)** | `stage02_deep_verify.py` / Stage 10 | Ran real **`diamond 2.2.9 blastp --sensitive`** against 87 curated UniProt ET/M1/M4/M5 reference proteins (**2,693** total hits; **237** clean DIET homologs after removing the `MtrA_mba` methanogen gene-symbol collision). |
| 2.4-4 | **Upgraded 6-step protocol (29 Dec 2026 PDF) executed** (`SignalP 6.0`/`DeepTMHMM`/`PSORTb 3.0`/`InterProScan` CLI absent locally) | **RESOLVED (most-feasible)** | `stage02_step04_upgraded_protocol.py` | Used **free UniProt REST API** (`193/757` mapped: `SignalP=35`, `TM=114`, `Pfam`/`InterPro`) + **Kyte-Doolittle biophysical fallback** (`608/757` explicitly tagged), `±5` same-strand operon check (`684 → 39` **`DIET_cluster`**!), strict `pLDDT≥70, E≤1e-5, qcov≥70%` (`7` `putative_structure_recovered(*)`, `6` FP rejected; `OmcZ` cryo-EM core noted at `qcov=0.54`; Foldseek API omits `TM-score`), and **`son` vetoed** (Holmes et al. 2022). Broad `epili_strict` still flags `626` hypotheticals until operon+3D gating (`645` pending 3D/ColabFold). |

---

## Stage 2 — Step 2.5: Hypothetical ET Candidate Selection for ColabFold

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 2.5-1 | **2 of 30** Tier-1 hypotheticals (`DESPR_RS09490`, `GMET_RS18125`) had **no precomputed AlphaFold DB entry** and remain `PENDING_GPU_COLABFOLD` | **Yes (optional)** | Google Colab GPU / Stage 10 | **28/30** Tier-1 hypotheticals retrieved **real AlphaFold DB PDBs** (`26` with mean `pLDDT ≥ 70`, `70.7–94.3`; `2` `< 70` flagged & skipped: `GMET_RS00610` `66.0`, `RFER_RS15665` `63.4`) in `step05_alphafold_db_results.tsv`. |
| 2.5-2 | Neighbor rule (`±2` CDS around Step 2.4 ET hits) captures some non-ET hypotheticals co-localized in operons | **No (by design)** | Stage 10 / Step 2.6 | Kept strictly in `TIER2_ET_NEIGHBOR_ONLY` (405 entries) rather than the Tier-1 priority FASTA (30 entries). |

---

## Stage 2 — Step 2.6: Foldseek Structural Search Queue Preparation

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 2.6-1 | **All `26/26` `pLDDT ≥ 70` Foldseek queries COMPLETE** (`117` total rows, `72` high-conf `e≤1e-3, prob≥0.90`, `45` weak/noise excluded cleanly); **9** distinct recoveries written back to **`patched_gff3/` + `patched_faa/`** | **RESOLVED** (only 2 lacking AFDB pending GPU) | `stage02_solve_medium_issues.py` | Retried 6 timeouts with **`afdb50`** → **6/6 recovered (`prob=1.0`, `e=10^-9` to `10^-78`)**: `GMET_RS02990` (`Cytochrome C`, `1.8e-50`), `GMET_RS04140` (`Cytochrome C`, `2.6e-17`), `GMET_RS18335` (`Cytochrome c`, `5.9e-19`), plus `GMET_RS03005` (transparent self-hit `AF-Q39Y30`), `GMET_RS04565` (`6.4e-23`), `DHAF_RS16700` (`4.0e-9`). ESMFold2 (`biohub.ai/api/v1/fold`) returned `HTTP 401` (API key required), so `DESPR_RS09490` & `GMET_RS18125` stay honestly `PENDING_GPU_COLABFOLD`. |
| 2.6-2 | Fold similarity confirms structural homology only — not electrical conductivity or physiological expression | **No (by design)** | Stage 12 (#5) | Bench Measurement #5 is required to falsify DIET conductivity. |

---

## Stage 2 — Step 2.7: Strain × Module Capability Matrix (`27 × 8`)

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 2.7-1 | **`M1` (Propionate oxidation):** Original Stage 0 `v1.0` omitted `EC 7.2.4.3` (`K01604`) and `EC 1.1.1.40` (`K00029`) | **RESOLVED (Addendum `v1.1`)** | `step05_marker_sets_addendum_v1_1.md` | Preserved `v1.0` untouched; added KEGG-verified `OR` alternatives (`M1_01` `OR 7.2.4.3 / K01604`; `M1_04` `OR (1.1.1.37 AND 1.1.1.40 / K00029)`). **`C_M1` now holds `5` full carriers: `cgt*`, `dpr`, `pth`, `rfr`, `sfu`** (Pools A, B & C covered!). *Note: live MetaCyc `getxml` returned a browser proof-of-work check on `2026-12-28`, so MetaCyc was not bypassed — verified via KEGG + UniProt only.* |
| 2.7-2 | **`M5` (Acetoclastic methanogenesis) gives `4/4 (1.00)` false positives on 5 obligate hydrogenotrophs** (`mbg`, `mfi*`, `mhu`, `mmp*`, `mth`) via biosynthetic `acs` (`K01895`) + `CODH/ACS` | **RESOLVED (physiology table)** | `step08_m5_physiology_flags.tsv` | Raw `4/4` genomic score kept visible; separated **6 `TRUE_ACETOCLAST`** (`mac`, `mba*`, `mcj`, `mma*`, `mthr`, `mvc`) from **5 `OBLIGATE_HYDROGENOTROPH_BIOSYNTHETIC_ACS`** (+ `metz` `3/4`) for Stage 4.5/4.7. |
| 2.7-3 | **`M6b` (DIET) generic EC rule under-scores *Geobacter*:** `gsu` and `gme` both score `2/4 (0.50)` (lack `Rnf` and `1.18.1.3`) | **RESOLVED (two-column report)** | `step08_m6b_eet_machinery.tsv` | Generic `M6b_generic_EC` kept unchanged alongside transparent PDF Steps 2.4+2.6 **`M6b_EET_machinery_score (0–4)`**: **`gme=4/4`, `sat=4/4`, `gsu=3/4`, `rfr=3/4`, `son=3/4`, `dpr=3/4`, `dsy=3/4`, `sfu=3/4`, `mac=3/4` (`STRONG_EET_MACHINERY`)**. |
| 2.7-4 | **6 `SAME_SPECIES_DIFF_STRAIN` KEGG genomes** (`cgt*`, `dsy*`, `mba*`, `mfi*`, `mma*`, `mmp*`) inherited KO calls from a sibling strain in KEGG `link/ko` | **Yes (optional)** | Local PGAP / KofamKOALA web | Flagged in `ko_strain_match` and `step08_carrier_sets.tsv`. Especially verify `cgt*` (sole `M1` `5/5`), `dsy*` (`M2`/`M3`/`M6a`), `mma*` (`M3`/`M4`/`M5`/`M6a`), and `mba*`/`mfi*`/`mmp*` before locking final consortia. |
| 2.7-5 | Unreachable `elif` branch in `M2_03` (`1.3.1.109` vs `1.3.8.1`), plus two caught API traps: `K19816` (yeast `MSS11`, removed) and `MtrA_mba` (methanogen `mtrA` != *Shewanella* cytochrome `mtrA`, excluded) | **RESOLVED** | Deep verification pass | Fixed `M2_03` branch order, cleaned `step03_confirmed_marker_kos_extended.tsv` (`227` rows), and cleaned `diamond_diet_homologs.tsv` (`237` rows). |

---

## Stage 2 — Step 2.8: Carrier Sets (`C_m`) & Stop-check A

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 2.8-1 | `M6a` `2/3 = 0.6667` edge case vs. strict `0.67` cutoff (`0.0033` below cutoff; note earlier config note had a typo `0.0003`, corrected in `config/pipeline_config.json`) | **RESOLVED** | Step 2.8 | Strict `0.67` enforced with zero rounding up. Verified **`0` strains** hit `2/3` (`21` scored `3/3 = 1.00`, `6` scored `1/3 = 0.33`). |
| 2.8-2 | **Stop-check A `M1` Pool A/B coverage:** Now **RESOLVED** via Stage 0 Addendum `v1.1` (`M1=5`: Pool A **`dpr`, `rfr`, `sfu`**, Pool B **`pth`**, Pool C **`cgt*`**) | **RESOLVED** | Stage 0 Addendum `v1.1` | Full anaerobic coverage in both Pools A and B backed by real KEGG-verified locus tags (`0` rounding up). |
| 2.8-3 | **`M5` `C_m` (11 strains) over-includes 5 obligate hydrogenotrophs** alongside the 6 true acetoclasts (`mac`, `mba*`, `mcj`, `mma*`, `mthr`, `mvc`) | **Yes** | Stage 4 | `M5_AUTOTROPHIC_FP_RISK` flag attached directly in `step08_carrier_sets.tsv` and `stop_check_A.txt` for physiology-based filtering in Stage 4. |
| 2.8-4 | `metz` (*Methanothermobacter* sp. MT-2) scores `3/4 (0.75)` partial on `M5` (missing `M5_02` CODH/ACS) — consistent with obligately hydrogenotrophic physiology and/or minor annotation divergence | **No (by design)** | Documented | Kept as `partial` (excluded from `C_M5`), alongside its Stage 1 `PENDING_TYGS_WEB` flag. |

---

## Stage 2 Status: **COMPLETE — 8 / 8 steps (ALL high- AND medium-priority issues RESOLVED; 26/26 `pLDDT≥70` Foldseek complete, 9 recoveries written back to GFF3+FAA; only 2/30 lacking AFDB pending GPU; Stop-check A: `PASS`)**

---

## Stage 3 — Step 3.2: VFDB Virulence Screen (`DONE`; Steps `3.1, 3.3–3.8` **SKIPPED**)

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 3.2-1 | Used official **ABRicate VFDB mirror** (`tseemann/abricate`, `35,165` translated CDS proteins) via `diamond 2.2.9 blastp` because `mgc.ac.cn` returned a WAF HTML page on `2026-12-31` | **No (good substitute)** | Documented | Exact SHA-256 (`3fb69702...`) logged; `pae` (`408`), `smar` (`52`), and `ppu` (`170` mostly motility/T6SS/pyoverdine) all sit safely in **Pool C**. |
| 3.2-2 | `ckl` (`3` strict: `groEL`, `pduA`, `eutM`) and `dsy` (`5` strict: `eutM2`/BMC, iron ABC) flagged `REVIEW_STRICT_VF_HITS`, though **all 21 Pool A/B strains have `0` toxins/hemolysins/cytolysins/T3SS/invasion genes** | **No (housekeeping homologs)** | Audited | Inspected gene-by-gene; none represent human-disease toxins. |
| 3.2-3 | `VFDB` is bacteria-centered (expect `0` strict hits in all `12` methanogenic Archaea) | **No (by design)** | Documented | Matches biology (methanogenic archaea are non-pathogenic BSL-1). |
| 3.0-1 | Remaining Stage 3 steps (`3.1 CARD/AMRFinderPlus`, `3.3 BacMet`, `3.4 geNomad`, `3.5 antiSMASH`, `3.6 QS`, `3.7–3.8`) remain **SKIPPED** by user decision | **Yes (optional later)** | Stage 4.6 note | Documented transparently; no AMR, prophage, or bacteriocin antagonism veto was evaluated. |

---

## Stage 4 — Step 4.1: Oxygen Requirement Split

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 4.1-1 | `rfr` and `son` are **facultative anaerobic Fe-reducers**, and `gsu` is **aerotolerant** (can use microaerobic O₂) | **Yes** | Stages 7 & 8 | Kept flagged (`FACULTATIVE_ANAEROBE_FE`) in `step01_oxygen_split.tsv`; must demonstrate anaerobic syntrophic growth in Stage 7–8. |
| 4.1-2 | `cgt`, `pae`, `ppu`, `smar` excluded to Pool C (negative controls only, outside reactor) | **No (by design)** | Documented | Matches PDF p. 11; prevents O₂-requiring/pathogenic strains from entering anaerobic consortium enumeration. |

---

## Stage 4 — Step 4.2: Temperature Split (`35 °C / 308 K` vs. `55 °C / 328 K`)

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 4.2-1 | **`rfr` (*R. ferrireducens* T118) has `Tmax = 30 °C` < Pool A `35 °C`** | **No (real biology)** | Strict cut + optional `30 °C` run | Strictly excluded from primary Pool A (`FAIL_TMAX_30_LT_35C`); kept documented for optional `30 °C` sensitivity analysis. |
| 4.2-2 | **`mthr` (*M. thermophila* TM-1) range `30–55 °C` spans BOTH `35 °C` and `55 °C`** | **RESOLVED** | Nearest-`Topt` rule | Assigned deterministically to **Pool B** (`|55−52.5|=2.5 °C` vs `|35−52.5|=17.5 °C`), flagged `PASS_SPANS_BOTH_ASSIGNED_NEAREST_OPT`. |
| 4.2-3 | Suboptimal temperatures: `son` sits at **`Tmax = 35 °C`** (upper edge); `gme`, `gsu`, `mbg` in Pool A and `mth`, `metz` in Pool B sit `≥5 °C` from `Topt` | **No (by design)** | Documented | Growth rates in Stages 7–11 should acknowledge suboptimal `T` distance; exact `Tmin`/`Tmax` for `ckl`/`sat`/`mac` are literature approximations. |
| 4.2-4 | Source variance noted for **`mvc`** (`opt 30–35 vs 37–40 °C`), **`mbg`** (`opt 37 vs 44–45 °C`), and **`mhu`** (`opt 35–37 vs 40–45 °C`) | **Partially** | Optional DSMZ/BacDive API check | Full overlapping ranges recorded transparently in `physiology_literature_27_strains.tsv`. |

---

## Stage 4 — Step 4.3: pH (`~7.0`) & Salinity Overlap Check

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 4.3-1 | **Salinity (`NaCl`) clash inside Pool A:** `mmp` requires marine `0.5–4.0% NaCl` (~110 mM Na⁺), `mac` opts `~1.2%`, `mba` opts `~1.0%`, while freshwater **`mcj`** is **salt-sensitive** | **Partially** | Stage 12 / reactor design | Non-blocking flag recorded in `step03_ph_salinity_check.tsv`; warn against co-culturing `mmp` with `mcj` without salt check. |
| 4.3-2 | **pH opt shift `≥ 0.5` from `7.0`:** `mba` (`opt 6.3`), `mcj` (`opt 7.6`), `mfi` (`opt 7.6`) — all `22/22` Pool A/B strains still overlap `pH 7.0` | **No (by design)** | Documented | Flagged in `step03_ph_salinity_check.tsv`; Stage 8.4 uses `pH 7.0`. |

---

## Stage 4 — Step 4.4: Donor-Substrate Capability Check

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 4.4-1 | **Genome vs. literature mismatches:** `sat` (`YES` butyrate lit vs `M2 2/5` annotation gap), `dsy` (`M2/M3` full vs needs external EA), `gsu` (`M1 4/5` vs `NO` propionate lit), `son` (prefers lactate/formate, **not** Stage 0 propionate/butyrate/ethanol/acetate) | **Yes** | Stage 4.7–4.8, Stage 5 & Stage 8 | Explicitly listed in `step04_donor_substrate_summary.md`. `gsu` retained in Pool A oxidisers via acetate; `son` flagged outside Stage 0 donors unless lactate/formate is added. |
| 4.4-2 | Actual **reactor-condition `ΔG′ < 0`** check not yet computed | **Yes** | Stage 8.4 (`equilibrator-api`) | Marked `PENDING_STAGE_8_4_EQUILIBRATOR` in `step04_donor_substrate_capability.tsv`. |

---

## Stage 4 — Step 4.5: Verified Kinetics (`v2` — 109-DOI Workbook)

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 4.5-1 | Strain-specific kinetics gaps (`mvc`, `metz`, `mmp` H₂ `Ks`, `propionate/butyrate/ethanol Ks` = `NR`) | **Partially (RESOLVED for `mba`/`mma`/`mcj`/`mfi`/`mhu`/`mth`/`mthr`)** | 109-DOI workbook | `step05_kinetics_h2_acetate.tsv` upgraded to all **27 strains** backed by **109 unique DOIs (`0` missing)**; unmeasured constants kept explicitly as `NR` / `N/A`. |
| 4.5-2 | `mthr` v1 `22.0 mM` was purified Ack `Km`; `mfi` batch `H2 Km = 6.0 uM` vs infinite-dilution `0.386 uM` | **RESOLVED** | 109-DOI workbook | Replaced with whole-cell `mthr Ac Ks = 17.40 mM` (`thr = 0.220 mM`) and artifact-free `mfi H2 Km = 0.386 uM` (`thr = 6.5 Pa`). |
| 4.5-3 | `Bioaugmentation & DIET Params` (8 scenarios: `1:1:1` ratio, `10%` dose, washout `D=0.0021–0.0042 h-1`, EB-DIET `0.25–0.50 mol ATP/mol`, **`2–4 g/L NaCl` window**, VFA shock `1,500–4,000 mg/L`, poised cathode **`-0.7 V` disruption warning**) | **Yes (downstream input)** | Stages 0.7 / 8 / 9 / 11 | Saved in `stages/04_filter/raw-data/bioaugmentation_diet_params.tsv` for COMETS/FLYCOP/dFBA simulations. |

---

## Stage 4 — Step 4.6: Apply Stage 3 Risk & BSL Flags (`v2`)

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 4.6-1 | Pathogenicity / virulence screen | **PARTIALLY RESOLVED (`3.2 VFDB` + `BSL` DONE)** | Step 3.2 + 109-DOI | **`0` BSL-2 and `0` strict (`80/80`) VFDB hits** across all `18` active Pool A+B strains! `pae` (`BSL-2, VFDB=408`), `smar` (`BSL-2, VFDB=52`), and `ppu` (`BSL-1 HV1, VFDB=170`) remain isolated in Pool C. Steps `3.1, 3.3–3.8` (`CARD`, `AMRFinderPlus`, `BacMet`, `geNomad`, `antiSMASH`, `QS`) remain `SKIPPED_BY_USER`. |

---

## Stage 4 — Step 4.7: Frozen Candidate Consortium List (`v2` — `itertools`)

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 4.7-1 | **Pool B (`55 °C`) has `0` consortia with `5/5` strict `M1–M5` coverage** (`pth` is `3/5` partial on `M3` — no `M3` full carrier in Pool B!) | **No (real biology)** | Stage 8–9 | All `7` Pool B consortia retained honestly (`m1_m5_covered_count = 4`, covering `M1, M2, M4, M5`) for evaluation at `55 °C`. |
| 4.7-2 | **`mmp + mcj` salinity clash** (`344` consortia in v1) | **RESOLVED (eliminated → `0`)** | 109-DOI exclusion | Marine `mmp` excluded (`EXCLUDE (Marine Salinity)`). Remaining `167` `mac + mcj` consortia flagged non-blocking `SALINITY_CHECK_mac_2to4gL_vs_mcj` (`2–4 g/L NaCl` DIET stimulation window). |
| 4.7-3 | **`dpr` SRB competition caution; `sat` & `mvc` HOLD; `gsu` `35 °C` upper edge; `metz` TYGS/kinetics pending** *(note: `dsy` and `ckl` now excluded!)* | **Yes** | Stages 5–9 | Tagged directly in `step07_candidate_consortia.tsv`; strict `KEEP`-only subset (`4×7 = 742` consortia, `191` full `M1–M5`) flagged via `strict_keep_only = YES`. |

---

## Stage 4 — Step 4.8: Frozen Exclusion Ledger (`v2`)

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 4.8-1 | `physiology_literature_27_strains.tsv` originally cited summary labels without DOIs | **RESOLVED** | 109-DOI workbook | `step05_kinetics_h2_acetate.tsv` and `step08_exclusion_ledger.tsv` now carry exact verified DOIs (`109` unique, `0` missing citations). |
| 4.8-2 | `v1 → v2` pool changes (`ckl`, `dsy`, `mmp` excluded; `son` → `Pool_C` negative control; `rfr` `Tmax<35 °C` + no AD DIET) | **RESOLVED (diff logged)** | `step08_v1_vs_v2_diff.md` | Full `v1` snapshot preserved in `stages/04_filter/output/v1_pre_109doi/` — zero silent overwrites. |

---

## Stage 4 Status: **COMPLETE — v2 (109-DOI + Step 3.2 VFDB Verified; `21/21` deliverables; `2,659` frozen consortia: `2,652` Pool A [`742` strict `KEEP`-only] + `7` Pool B)**

---

## Stage 5 — Steps 5.1–5.3: Published GEMs + `CarveMe 1.6.6` vs. `gapseq 2.1.0`

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 5.1-1 | **`mba` (`iMG746`)** is reconstructed for **str. Fusaro**, while our Stage 1.7 assembly is **str. MS** (`GCF_000970025.1`) | **Partially** | Stage 5.4 / 5.6 | Strain mismatch noted transparently in `step01_published_gems_inventory.tsv`; same species, high conservation (`Mbal=100%, Cbal=100%, μ=0.02076` vs lit `0.021 h⁻¹`). |
| 5.1-2 | **`gsu` (`iRM588`, 2006)** has **`0.0%` metabolite formula/charge coverage** (`score = 38.3`) | **RESOLVED** | 3-way benchmark | Benchmarked directly against `CarveMe` (`95.6`) and `gapseq` (`95.0`); modern `CarveMe` selected (`100%` Fcov, `100%` Mbal, `CLEAN_ZERO` ATP loop). |
| 5.1-3 | **`iJS747`** (`opencobra`, labeled `gme`) contains **`GSU*`** tags (not `Gmet*`); **`iVS941`** (`mac`) has **`0` GPR genes** | **RESOLVED** | Step 5.1 audit | Both explicitly rejected in favor of **`iAF987_BiGG`** (`gme`) and **`iMB745_opencobra`** (`mac`). |
| 5.1-4 | **Hamilton 2015 models (`iSfu648`, `iMhu428`)** show **`LOOP_DETECTED`** (`ATPM = 1000.0`) with all boundary uptakes closed, and `iMhu428` has default `μ = 0.0` (closed H₂/formate bounds) | **RESOLVED** | Step 5.9 | Both had `83.5–84.9%` reversible reactions with nested ATP loops. Built `gapseq 2.1.0` replacements (`mhu`, `sfu` via `run_gapseq_mhu_sfu.sh`): **`100%` Mbal/Cbal, `ATPM = 0.0`, `0` SBML errors** (Hamilton 2015 archived in `step08_final_models/`). |
| 5.2-1 | **Near-tie Bacteria (`sat`: `CarveMe 92.9` vs `gapseq 92.6`; `gsu`: `CarveMe 95.6` vs `gapseq 95.0`):** `CarveMe` had **`80.5–81.5%` charge balance** (`250`/`271` imbalanced rxns) | **RESOLVED** | Step 5.9 | Swapped `gsu` and `sat` to **`gapseq 2.1.0`** (`100.0%` Mbal/Cbal, `ATPM = 0.0`, ModelSEED unified; `CarveMe` archived in `step02_carveme/`). |
| 5.3-1 | **`CarveMe 1.6.6` `universe_archaea.xml.gz` STILL lacks `MCR`, `CoM`, `CoB`, `H4MPT`, `MFR`** (only `ch4_c` reaction is carbon-phosphorus lyase `CPL`, plus `3/7` have ATP loops!) | **RESOLVED** | Step 5.3 (`gapseq`) | **`gapseq 2.1.0` won `7/7` Archaea (`95.0–96.9` vs `56.3–68.0`):** all `7/7` have `MCR+MTR+Hdr=YES`, `5/5` cofactors, `nonCPL CH4=YES`, `100%` Cbal, `CLEAN_ZERO` ATP loops. |
| 5.3-2 | **Mixed ID namespaces across the `18` GEMs** (`10` ModelSEED + `7` BiGG + `1` KEGG `sfu`) | **PARTIALLY RESOLVED (3→2 NS)** | Step 5.9 | Lone **`KEGG`** namespace eliminated! Now **`14` `ModelSEED` + `4` `BiGG`** (`gme, mac, mba, mth`); updated `18 × 15` exchange ID map in `step09_exchange_id_map_18_models_v2.tsv`. |
| 5.3-3 | Default draft uptake bounds were unphysical (`μ = 12–151 h⁻¹` on `gsu, sat, sfu, mth, mhu`; `O₂` open in `gsu, sat, mthr, mvc`; `EX_biomass_e`/`EX_ch4_e`/`EX_pyr_e` open in `mth`) | **RESOLVED (baseline)** | Step 5.9 (refine in 7.1) | **`O₂ = (0,0)` on `18/18`**; stray uptakes shut & `H₂` capped at `-40` → all **`18/18` grow anaerobically at realistic `0.02076–0.22329 h⁻¹`**. Stage 7.1 sets reactor-specific bounds. |
| 5.3-4 | Steps **`5.4` (deep `M4/M5` check), `5.5–5.6` (diff report), `5.7` (extracellular `e⁻` pseudo-metabolite)** are still pending | **RESOLVED** | Stage 5.4–5.8 | All 8/8 Stage 5 steps executed, audited, checksummed, and verified (`18/18` SBML L3V1 FBCv2). |
| 5.4-1 | **6 / 11 Archaea flagged for guild tuning** (`mbg, mfi, mth, mac, mthr, mhu`, plus `mhu/mbg` missing 3 Wolfe steps) | **RESOLVED (`11/11` PASS)** | Step 5.9 | `O₂=0` everywhere; `rxn15962_c0` flipped anabolic in `mbg/mfi/mhu` + 3 balanced `M4` steps (`rxn06294/03020/42401`) added to `mbg/mhu`; `mac` `CODHr` enabled & `EX_co_e` shut; `mth` stray uptakes shut; `mthr` `H₂=0` + gap-filled `rxn06696` off. **`11/11` guild retests PASS.** *(Residual note: `mth` still lacks `fdhC` transporter.)* |
| 5.4-2 | **`mac` (`iMB745`)** reported `4/5` cofactors under automated label match | **RESOLVED (`11/11` `5/5`)** | Step 5.9 | Recognized `h4spt_c` (tetrahydrosarcinapterin, Methanosarcina analog of `H₄MPT`) → **`11/11` Archaea have `5/5` cofactors**. |
| 5.5-1 | `6 / 18` published-primary strains lacked a `gapseq` second reconstruction | **PARTIALLY RESOLVED (`14/18`)** | Step 5.9 | Built `gapseq` for `mhu` & `sfu` (`14/18` now dual-built!). Only **`4/18`** (`gme, mac, mba, mth`) remain optional if shortlisted in Stage 9. |
| 5.6-1 | Mixed namespaces across final `18` GEMs (`14` ModelSEED + `4` BiGG) + dead-end `EX_cpd01024_e0` (`CH₄`) on non-methanogenic Bacteria | **RESOLVED (dead-end removed; map v2)** | Step 5.9 | Removed dead-end `cpd01024_c0/e0`, `rxn10471_c0`, `EX_cpd01024_e0` from non-methanogenic `gapseq` Bacteria (`dpr, gsu, pth, sat, sfu, swo`). Use `step09_exchange_id_map_18_models_v2.tsv` in Stage 8. |
| 5.7-1 | **`e_diet_e` / `e_diet_e0` (`charge = -1`, `formula = ""`) is an explicit non-atomic modelling assumption**, NOT proof of biological conductivity | **No (by design)** | Stage 12 test #5 | Documented in SBML notes & `step07_diet_e_bookkeeping.md`; default bounds `(0.0, 0.0)` OFF; **`0` new ATP loops** across all `11` wired models (`OFF` and `OPEN`). |
| 5.7-2 | **Legacy all-zero-charge SBMLs:** `mac` (`iMB745`, `715/715 charge=0`) & `mba` (`iMG746`, `718/718 charge=0`) | **RESOLVED (`100.00%` metabolic!)** | Step 6.2 | Step 5.9 restored initial charges (`93.0%`/`92.8%`); Step 6.2 copied `68` missing formulas to `mac` (`65` from `mba` + `3` own `_c`), fixed `METSOXR2`/`citrac_c`, anchored redox/cluster/phospholipid charges + integer propagation (`104` edits `mac`, `32` `mba`) → **`mac` & `mba` `100.00%` Mbal & `100.00%` Cbal (`0` residuals)**! |
| 5.8-1 | **`mhu` (`iMhu428`) and `sfu` (`iSfu648`)** emitted `libsbml` consistency errors (duplicate `metaid="meta_"` and `fbc:chemicalFormula="none"`) | **RESOLVED (`18/18` `0` errors)** | Step 5.9 | Replaced by clean `gapseq 2.1.0` builds (`+` anaerobic `HemN/HemG/ThiH/5'-dA` salvage from `dpr` so `sat μ=0.17060`, `sfu μ=0.18816` with `O₂=0`): **`18/18` models pass `libsbml.checkConsistency()` with `0` `sev ≥ 2` errors**. |

## Stage 5 Status: **COMPLETE & REMEDIATED — `9 / 9` steps (`5.1–5.9`) PASS (`18/18` SBML L3V1 FBCv2 in `step09_remediated/`)**

---

## Stage 6 (GATE 1) — Steps `6.1–6.3`: `MEMOTE` Baseline, Mass/Charge Repair, EGC Audit

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 6.1-1 | **`mac` (`41.09%`) and `mba` (`41.76%`)** show low baseline **total** `MEMOTE` scores (vs `84.98–89.53%` for the other `16/18` models) | **RESOLVED** | Step 6.6b | Backfilled exact-ID local BiGG/API MIRIAM annotations (`12,742` mets, `25,643` rxns — zero guessed IDs) + standard SBO terms: **`mac` jumped `41.09% → 86.63%` (`+45.54 pp`, `Cons 98.81%`, `SBO 81.82%`)** and **`mba` `41.76% → 86.68%` (`+44.92 pp`, `Cons 98.87%`, `SBO 81.82%`)**! |
| 6.1-2 | **`MEMOTE` flags `DIET_e_export`/`DIET_e_uptake` (`e_diet*`) as mass-unbalanced / formula-absent** (`1` flagged rxn & `1` met per DIET-wired model) | **No (by design)** | Stage 5.7 / 12 test #5 | Intentional non-atomic extracellular electron pseudo-metabolite (`formula=""`, `charge=-1`, **`ΔQ == +0.0` on `11/11`**). Verified `0` real metabolic mass/charge errors after Step 6.2. |
| 6.1-3 | **`MEMOTE 0.17.0` `close_boundaries_sensibly()` bug:** silently flips backward-irreversible `(-1000, 0)` reactions (`reversibility == False`) to `(0, 1)`, creating phantom nucleotide/AcCoA EGCs (`46` hits across `dpr, gme, gsu, mma, mthr, mvc, sat, sfu`) | **RESOLVED** | Step 6.3 (`6.6` confirms) | Canonicalized **`1,133`** backward-irreversible reactions across `16/18` models to forward `(0, -lb)` with stoichiometry `× -1` (`|Δμ| ≤ 4.82 × 10⁻¹⁰` everywhere). `MEMOTE-CBS` 6-sink EGC hits dropped **`46 → 0`**! Official `memote report snapshot` re-run in **Step `6.6`** will also re-verify cofactor items `MNXM558` (`mcj, gme`) & `MNXM7517` (`mcj, mfi, mhu, mma, mthr, mvc`). |
| 6.2-1 | **Macromolecular biomass pseudo-reactions (`mth` `6` `*_DH` rxns; `mac` `7` `*_met`/`overall` sub-rxns)** lack atomic formulas on polymer pools (`*_DH_c`, `*_met_c`) | **No (standard GEM convention)** | Documented transparently | Excluded from metabolic-only balance % (`18/18` = **`100.00%` Mbal & `100.00%` Cbal**, `0` residual metabolic issues); `all_after` logged transparently in `step02_before_vs_after_balance.tsv`. Never guessed polymer stoichiometry. |
| 6.2-2 | **`gme` `GLA` (UDP-glucuronate 4-epimerase, EC `5.1.3.6`)** & **`mac` `METSOXR2` / `citrac_c`** carried published-model typos | **RESOLVED** | Step 6.2 | Fixed `udpgalur_c` (`C15H19N2O18P2, q=-3`) + removed spurious net `nad -> nadh + 2 h` in `gme` `GLA`; restored omitted product `met_L_c` in `mac` `METSOXR2` and exact `C5H4O4` for `citrac_c`; `cpd27485=R` / `cpd27448=CH2R` fixed `mma/mthr/mvc` (`rxn24606/24607`). All `147` edits logged in `step02_repair_log.tsv`. |
| 6.3-1 | **Trivial Type-III mirror loop if testing `NADH + H+ -> NAD+ + H2`** against reversible `rxn05887_c0` (`Hydrogen:NAD+ oxidoreductase`) | **RESOLVED (test definition)** | Step 6.3 | Replaced `*_H2` mirror sinks with canonical Fritzemeier (2017) / MEMOTE `red -> ox + n H+` sinks (`NADH_ox..Fdred_ox`). `29` `Mode A+B` & `11` `Mode C` runs = **`0` EGC hits** across all `15` sinks; `6/6` DIET acceptors show exact `NADH_ox = 500.00000` only when `EX_e_diet` is opened (proving `2 e⁻ : 1 NADH` wire function). |
| 6.4-1 | **Default `gapseq` medium leaks (`D-Glucose = -5` in `mbg/mfi/mhu/mvc/swo`; `methyl sulfide`/`MTTL` in `mma/mvc`; open ethanol import in `8/8` `gapseq` Archaea up to `15.0 CH₄`!)** | **RESOLVED** | Step 6.4/6.5 | Added balanced glycogen synthesis `rxn05740_c0` from `metz` to `mbg/mfi/mhu`, closed `EX_cpd00027_e0`, `EX_cpd00450_e0`, `EX_cpd00324_e0`, unlocked `rxn90001_c0` (EtfAB-Bcd rev, `0` EGCs) in `swo/sat`, closed `mth` `FORt` (`gpr=''`), and blocked ethanol import (`rxn08428_c0`/`rxn08427_c0`) across all `8` `gapseq` Archaea (`mfi` confirmed via `HiGHS`: `0.00250 CH₄`). **`100` PASS / `7` NOTE / `2` GAP of `109`; syntroph no-sink `μ = 0.00000–0.00003`.** |
| 6.4-2 | **`2` phenotype gaps (`GME_ETOH_DIET`, `GSU_ETOH_FUM`) + `2` `gsu` fumarate-fermentation background notes (`GSU_PROP_FUM`, `GSU_BUT_FUM`)** | **RESOLVED (except `gsu` `FUM` ferm. / `+0.06` prop)** | Step 6.6b | Re-wired `gme` `DIET_e_export` to outer-membrane cyt *c* (`2 omchr_e → 2 omcho_e + 2 e_diet_e`, `ΔQ=0`): **`GME_ETOH_DIET = 0.13304 h⁻¹`**, **`GME_AC_DIET = 0.05396 h⁻¹`** (lit `0.050`). Blocked `gsu` ethanol import (`rxn08428_c0`/`rxn08427_c0`): **`GSU_ETOH_FUM = 0.44211 == GSU_FUM_SOLO`**. Residual note: `gsu` `gapseq` ferments fumarate alone (`0.442`) and shows `+0.061` with propionate (`0.503`). |
| 6.5-1 | **`mba` (`iMG746`) & `mcj` (`gapseq`) dead-end `NADH`-based `DIET_e_uptake` (`0.00` / `0.15 CH₄`)** | **RESOLVED** | Step 6.5 | Re-wired `DIET_e_uptake` to exact atom- & charge-balanced ferredoxin reduction (`2 Fd_ox + 2 e_diet → 2 Fd_red`, `ΔQ = +0.0`, `0` EGCs) → **`mba = 10.00`, `mcj = 10.00` (`Y = 0.125`)**; **`11/11` Archaea PASS**! |
| 6.5-2 | **`gapseq` retains `FDH` (`rxn08518/90070/90072`) in `mcj/mma/mthr/mvc` (`FOR → 8–10 CH₄`) + `mthr` genomically carries hydrogenases (`forced H₂ = 10.00`)** | **RESOLVED (`FOR = 0.000`)** | Step 6.6b | Flipped `rxn05559_c0` (`for` symport) to canonical export-only (`for_c0 + h_c0 → for_e0 + h_e0`, `(0,1000)`) in `mcj/mma/mthr/mvc`: **`FOR_net = 0.000` on all `4/4`** even with external formate open (`M5 = 20.000` intact); `mthr` `EX_cpd11640_e0.lb = 0` keeps native `M4 = 0.00`. |
| 6.6-1 | **Post-repair official `MEMOTE 0.17.0` residuals** (`54` baseline EGC flags; `swo` `89.31% → 84.41%`) | **RESOLVED (`0` real EGCs; `swo 88.98%`)** | Step 6.6b | Deleted `mthr` disabled `rxn06696_c0`; set `swo` default `butyrate = -0.708` (Stage 7.1 workbook, `D-Glc = 0`, no-sink `μ = 0.00000`) → **`swo 88.98%`**. All `8` `MNXM558`/`MNXM7517` flags are confirmed `MEMOTE` `RuntimeError` lookup misses (`MNXM2178`/`MNXM12235` absent). Standalone `detect_energy_generating_cycles(MNXM3)` confirmed **`0.000000e+00` (`[]`)** on both `gsu` & `mthr` (pytest's `2` flags were `> 0.0` zero-tolerance warm-start noise!). **All `18/18` models score `84.98%–89.51%` (mean `88.56%`).** |

## Stage 6 (GATE 1) Status: **COMPLETE & POLISHED — `6 / 6` steps + `6.6b` | `GATE 1 / Stop-Check B`: `PASS` ([stop_check_B.txt](analysis/stop_check_B.txt)) — `18/18` SBML L3V1 FBCv2 in `stages/06_qc/output/step06b_polished/` (`84.98%–89.51%`, mean `88.56%`, `18/18` `100.00%` Mbal/Cbal, `18/18` stoich passed, `0` SBML err, `0` real EGCs, `11/11` `CH₄` guilds PASS, symlinked into Stage 7)**

Next: **Stage 7 — Solo baseline simulations (`7.1` medium/bounds, `7.2` `pFBA`, `7.3` `FVA`, `7.4` auxotrophy scan, `7.5` obligate-syntrophy flags)**.

---

## Stage 7 — Steps `7.1–7.5`: Solo Baseline, `pFBA`, `FVA`, Auxotrophy & Syntrophy

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 7.1-1 | **Workbook coverage gaps & model-ID differences:** omits Pool B `metz`/`mth` and Pool A `mvc`; includes excluded `ckl`; cites `iRM588` (`gsu`), `iSfu648` (`sfu`), `iMhu428` (`mhu`), `iAF692` (`mba`: `GAM=70/NGAM=1.75` vs `iMG746` `65.18/2.00`), and `EX_cpd15574_e0` (vs `EX_wo4_e`/`EX_tungs_e`) | **Documented transparently** | `step01_wb_vs_sbml_audit.tsv` | Active GEMs remain polished Gate-1 `step06b_polished/`; `metz/mth/mvc` use documented defaults; `ckl` logged as `EXCLUDED_IN_STAGE_4_V2`; `gme` `GAM/NGAM` (`79.30/0.81`) matches workbook exactly; tungstate mapped cleanly across namespaces. |
| 7.1-2 | **`NR` uptake bounds** (`gme` EtOH/Prop/But, `sat` But, `pth` Prop, `dpr` Prop, `mma/mvc` Ac, `mfi/mhu/mbg/metz/mth` H₂) + **`gsu`/`pth` solo `L-Cysteine = -1.0` cap** | **PARTIALLY RESOLVED (42-run sweep)** | Step 7.6C (sweep further in 9/11) | Completed `14×3=42` `low/baseline/high` sweeps (`step06_nr_sensitivity_sweep.{tsv,md}`). Sensitive bounds (`gme` EtOH/Prop/But, `mma/mvc` Ac, `mfi/metz/mth` H₂) flagged for Stage `9/11`. **Caught solo-medium artifact:** without an electron sink, `gsu` (`0.01831`) & `pth` (`0.01390`) hit `L-Cysteine=-1.0` + trace-AA caps (`Ac`/`Prop=0`); tighten `L-Cysteine` (`≤ -0.05`) in Stage `8–9` cocultures! |
| 7.3-1 | **`loopless=None` in full-genome FVA & `Step 7.3b` (`eQuilibrator 3.0`)** (`optlang.scipy` HiGHS stalled in FVA; `pytfa` absent) | **RESOLVED (7.3b + 7.6A; full-genome CFF in Stage 9)** | Steps 7.3b & 7.6A | Installed isolated **`eq_env` (`equilibrator-api 0.6.0`, MD5-verified Zenodo cache)** and computed `ΔG°′`/`ΔG′` at `35 °C` & `55 °C` (`9` rxns). Ran **`loopless='cycleFreeFlux'`** (`0.95`/`0.90`) on all `18/18` key exchanges (`231` rows; `14/18` pure batch, `4/18` per-rxn fallback w/ `12/462` std solves). **`mth` full-genome (`619` rxns) unbounded dropped `31 → 2` (`4.5 s`, `-93.5%`)!** |
| 7.3b-1 | **`equilibrator-api 0.6.0` lacks full `ΔH°` enthalpy terms** (`standard_dg_prime()` shifts `35→55 °C` only via Legendre `pH`/`I` transform where `Δn_H+ ≠ 0`); `M1_Prop_to_For` is `+24.75 kJ/mol` at `[For]=0.1 mM` | **No (upstream DB limit)** | Documented transparently | Exact `T` scaling IS included in `RT ln(Q)` and Henry's law `k_H(T)` (`M1` window shifts `0.39–8.25 Pa` @ `35 °C` → `1.39–26.65 Pa` @ `55 °C`). State `ΔH°` uncertainty in Stage `12`; keep `[For]` low-µM when testing formate transfer in Stage `8.4`. |
| 7.4-1 | **BiGG exchange coverage varies (`gme` `4/31`, `mth` `5/31`)**, `mbg` paired auxotrophy, and `gapseq` empty-GPR masking | **RESOLVED (KO cross-check + pair found)** | Step 7.6B & 7.6D | Confirmed `mbg` exact synthetic-lethal pair: **`(Glycine, L-Serine) → μ = 0.00000`** (`0.0161` each alone). Cross-checked all `28` `AUX` + `2` `mbg` calls vs Stage 2 KEGG KOs: **`9` `LIKELY_TRUE_GENOMIC_AUX`** (`dpr` Met/Tyr, `mba` pABA, `mhu` Ser, `pth` Met, `sfu` Met/Tyr, `swo` Met, `mbg` Ser) vs **`21` `LIKELY_MODEL_ANNOTATION_GAP`** (`His 4/4`, `Pro 3/3`, `B2 3–4/4`, `Lys 2/3`, `Thr 2/3`, `mbg Gly 2/2`). All **`4` masked vitamin checks** are **`Biotin (B7)`** (`swo/pth 1/3`, `mba/mac 0/3`). |
| 7.5-1 | **Standard FBA allows syntroph `H₂`/formate export without enforcing `pH₂ < 10 Pa` (`ΔG′ < 0`)** | **PARTIALLY RESOLVED (windows computed)** | Step 7.3b → enforce in Stages `8.4/9/11` | `7/7` donors are strictly sink-dependent (`NO_SINK μ = 0.00000–0.00005`). Exact `ΔG′ < 0` `pH₂` ceilings now quantified (`35 °C`: `M1 < 8.25 Pa`, `M2 < 59.32 Pa`, `SAOB < 4.85 Pa`; `55 °C`: `M1 < 26.65 Pa`, `M2 < 300.91 Pa`, `SAOB < 12.46 Pa`) for enforcement inside Stages `8–11`. |
| 7.6-1 | **`gsu` `FUM_SOLO` fermentation artifact** (`fum=-14, Ac=0 → μ=0.26866, H₂=+22.77, Ac=+11.22, CO₂=+26.35`) | **Mitigated (enforce in Stage 8–11)** | Step 7.6D | Root cause traced to two empty-GPR `gapseq` auto-gapfills: **`rxn05938_c0` (`PFOR`, `gpr=''`, `-11.93`)** and **`rxn90057_c0` (`Ech`, `gpr=''`, `+11.92`)**. Enforce **`EX_cpd00106_e0 = 0`** in ALL Stage `8–11` AD cocultures (`gsu` runs on `acetate + DIET` only!). |

## Stage 7 Status: **COMPLETE — `7 / 7` (`7.1–7.5` + `7.3b` + `7.6`) PASS (`18/18` `μ=0.014–0.106 h⁻¹`, `pFBA`, `FVA 0.95/0.90` + `cycleFreeFlux` [`mth 31→2`], `eQuilibrator 3.0` `35/55 °C`, `558` dropouts + `30` KO checks + `mbg Gly+Ser`, `42` `NR` sweeps, `gsu` root cause, `7/7` sink-dependent)**

Next: **Stage 8 — COMPLETE (`55/55` pairs)** → proceed to Stage 9 (`GATE 2`).

---

## Stage 8 — Steps `8.0–8.5`: Pair Screen, Two-Mode Coupling (`MIET` vs `DIET`) & `ΔG′`

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 8.0-1 | **Legacy BiGG `iAF987` (`gme`) stored `283` non-zero `objective_coefficient` entries** (causing `reframed` to misidentify biomass as `R_EX_cpd00207_e0`) | **RESOLVED** | Step 8.0 | Reset `gme` to single canonical `BIOMASS_Gm_GS15_WT_79p20M` objective; verified **`18/18` `reframed == cobra`**. |
| 8.0-2 | **`38/2,204` (`1.7%`) rare BiGG-only extracellular mets lacked ModelSEED xrefs** (`gme:24, mba:7, mth:5, mac:2`) | **RESOLVED (audited)** | Step 8.6A | Full audit saved in `step06_unmapped_38_bigg_audit.tsv`: **`0/38` are central AD, syntrophy, AA, or vitamin cross-feeding intermediates** (`elao/elcr/omc` pools, heavy metals `tc/u/v/mn4`, LPS/lipids, chloroethanes; lone trace metal `mth ni2_e → cpd00244` noted). |
| 8.1-1 | **`smetana 1.2.1` CLI hardcodes `min_growth=0.1` and `legacy.Community(interacting=False)` returns `fobj=0.0` in `reframed 1.6.0`** | **RESOLVED** | Step 8.1 | Wrapped cleanly in `code/stage08/stage08_step01_smetana.py` (exact Zelezniak 2015 `MIP` via `M_min(A) ∪ M_min(B)` + official `mro_score`, `SCIP` MILP, `min_growth=0.01`, **`55/55 OK` in `51.9 s`**). |
| 8.2-1 | **Forced `1:1` equal-biomass (`μ_a == μ_b`) + `0.005 h⁻¹` cutoff pushed `swo`, `pth` into `NEITHER`** | **RESOLVED** | Step 8.6A | Replaced with **exact `SteadyCom` (Chan et al. 2017)** (`X_a+X_b=1, X_i∈[0.05,0.95]`, `μ≥0.001 h⁻¹`): **`swo` (`8/8`), `pth` (`3/3`) all recovered** (e.g., `pth+mth` `μ*=0.00294, CH₄=+0.229`; `swo+mhu` `μ*=0.00195, CH₄=+0.124`, `MIET-only`!). |
| 8.2-2 | **`gme + mcj` `DIET` (`e⁻=+80`, `CH₄=0.000`) — CRITICAL uncoupled `e_diet_pool` bug caught in `Step 8.2`!** | **RESOLVED** | Step 8.6A | Root cause traced: `Step 8.2` skipped connecting `e_diet` to `e_diet_pool` AND `mcj` exported `CO (+3.12)` + `Val/Leu (+0.45)`. Fixed `EX_POOL_e_diet = (0,0)` (max `|v_a+v_b| = 3.55e-15` across all `110` runs!), blocked `CO` (`EX_cpd00204_e0=0`), capped `AA/Vit ±0.05` → **`gme+mcj` `DIET μ*=0.09364` (`0.255:0.745`), `e⁻=±26.319`, `CH₄=+1.108`!** (`gme+mba`: `μ*=0.06871`, `e⁻=±13.016`, `CH₄=+0.870`, **`15.7×` over `MIET`!**) |
| 8.2-3 | **`mac`/`mba` `INFEASIBLE` in `MIET` on `dpr/sat/sfu/swo` (`6/110` runs)** | **RESOLVED** | Step 8.6A | Resolved `6/6` via variable-ratio `SteadyCom` (e.g., `sfu+mac` `MIET μ*=0.01336 [0.759:0.241], CH₄=+1.644`; `dpr+mba` `μ*=0.01259 [0.523:0.477], CH₄=+2.157`). |
| 8.4-1 | **2 nominal `ΔG′` fails at `35 °C` (`SAOB` `+0.32`, `M1→For` `+7.06`) & `328.15 K (55 °C)` `ΔH°` uncertainty** | **RESOLVED (box + van 't Hoff)** | Step 8.6B | Exact `100%`-feasible `35 °C` box quantified: **`pH₂ ∈ [0.39, 4.85] Pa` (nom `2.0 Pa`) & `[For] ≤ 3.99 µM` (nom `1.0 µM`)** (`28/28` exergonic). Exact `55 °C` van 't Hoff (`Thauer 1977`/`Amend & Shock 2001`): `M1` bias **`-0.05 kJ/mol` (`26.65` vs `26.82 Pa`)**, `M2` `+2.63`, `M3` `+1.10`, `SAOB` `-1.58`, `M4` `+3.41`, **`M4f` `-14.52`**, **`M5` `-6.52 kJ/mol`**. |

## Stage 8 Status: **COMPLETE & RESOLVED — `7 / 7` (`8.0–8.6`) PASS (`98.3%` harmonized + `38`-met audit, `55/55` `SMETANA` OK, exact `SteadyCom` `99/110` w/ `e⁻` err `3.55e-15`, `12` BOTH / `36` MIET-only / `3` NEITHER / `4` CUT_H2_COMP, `35 °C` box + `55 °C` van 't Hoff verified)**

Next: **Stage 9 — Steps `9.1–9.4` COMPLETE (`PASS`)** → proceed to Steps `9.5–9.9` (`GATE 2` / Stop-check C).

---

## Stage 9 (GATE 2) — Steps `9.1–9.4`: Candidate Gating, `PyCoMo 0.3.0`, Tier A `SteadyCom` & Tier B Sweeps

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 9.1-1 | **`Pool A` `DIET` pure-conductive eligibility is `423` (vs `1,664` mixed wired+non-wired)** | **No (real biology)** | Documented | Non-wired hydrogenotrophs (`mbg, mfi, mhu, swo`) lack `EX_e_diet_e0` and cannot accept electrons in strict `H₂/For=0` `DIET` mode; all `423` pure `DIET` + `2,645` `MIET` + `7` Pool B = `3,075` solves were evaluated. |
| 9.2-1 | **`PyCoMo 0.3.0` 5-member XMLs are `37–38 MB` (`~75–220 s` each) + substring collision (`mth` in `mthr`)** | **RESOLVED (priority 16 built)** | Step 9.2 | Prefixed colliding IDs with `org{idx}_` (`Pool_B_K4_00007` passed `err=0` in `57 s`). Built **`16/16` `0`-error `SBML L3V1 FBCv2`** models (`4` PDF controls + `TOP` `MIET`/`DIET` champions + `TOP2` Pool B); script supports on-demand resume for any other candidate (`--max-export 55`). |
| 9.3-1 | **Two initial bugs caught & fixed via exact re-scoring (`<1 s`, zero LP re-run needed):** `dG_base` sign/offset + `r_M* == '1'` vs carrier counts `0–3` | **RESOLVED** | Step 9.3 | Replaced hand-math constants with `_dgb_from_pcrit()` (matches `Step 7.3b` to **`0.00 kJ/mol`**!) and switched to `int(r_M*) > 0`. Full `599` survivors preserved in `step03_tier_a_survivors.tsv`; **`core51`** (`TOP20` each + `7` Pool B + `4` controls) swept in Step `9.4`. |
| 9.4-1 | **GLPK `time_limit` / stiffness on `Pool_A_K5_02155` `MIET` (`dpr,gme,mac,mvc,sfu`)** | **RESOLVED** | Step 9.10 | `GLPK(presolve=True, 30 s)` bisect proves `02155 MIET` is **`FEASIBLE` (`μ*=0.07390 h⁻¹`, `CH₄=7.4542`, `12.24 s`)** and `DIET` is **`FEASIBLE` (`μ*=0.11160 h⁻¹`, `CH₄=6.6893`, `+51.0%` faster)**; `presolve=False` returned `INFEASIBLE` (`31.52 s`), proving prior `0.00000` was strictly a `presolve=False` GLPK cycling artifact (`step10_02155_multisolver.tsv`). |
| 9.4-2 | **`Tier B` swept `core51` (`TOP20` each + `7` Pool B + `4` pos ctrls) rather than all `599` `WITHIN_10PCT` rows; `DIET` trades slightly lower `CH₄` at `μ*` for `+44%` faster growth** | **Documented (physics + scope)** | Step 9.5–9.6 | `599` survivors remain archived for promotion anytime. **`DIET` achieves `μ*=0.1116` (`S=0.96–1.00`) vs `MIET 0.0774` (`S≈0.85–0.94`)**, overtaking `MIET` at **`≤ 40 mmol e⁻/gDW/h`**; slightly lower `CH₄` (`6.84` vs `7.50`) is pure biomass carbon diversion (`Stage 0.2-7`). |
| 9.8-1 | **Strict original PDF flat `K=2` `T1` positive-control rule (`0/4 FAIL`)** | **Honest caveat (exact stoichiometry)** | Step 9.10 (`Stop-check C`) | Strict `T1` rule is **kept honestly as `0/4 FAIL`** (NOT relabeled `PASS`). Guild-matched **`T1c`** gives **`2/4` rank `#1`** (`sfu+mhu` `1/9` on `CH₄=1.5994` & `μ*=0.02271`; `gme+mba` `1/12` on `μ*=0.11135`; `swo+mhu` `6/6` & `pth+mth` `2/2` miss). **`T1d` `+M5` triads (`3/3 PASS`)** boost `CH₄` **`2.01–2.91×`** (`sfu+mhu+mcj` `1.599→3.328`, `swo+mhu+mcj` `0.150→0.435`, `pth+mth+mthr` `0.182→0.366`), proving classic `H₂`-only pairs need a 3rd `M5` partner (`step10_t1c_t1d_controls.tsv`). |
| 9.8-2 | **`T3` `Pool_A_DIET_K2` tied `p95` (`0.8696 == 0.8696`)** | **No (finite `n=12`; wording aligned)** | Step 9.10 | With `n_pop=12` (`1/12 = 8.3% > 5%`), strict `top > p95` is mathematically impossible for any discrete `n ≤ 20` (min `n_pop=21`). Standardized identically in `stop_check_C.txt` & `step08_validity_tests.md`: **`7/8 PASS (1 finite-sample tie: DIET K=2, n=12, rank 1/12)`** (`step10_t3_exact_stats.tsv`). |
| 9.8-3 | **`T2` methanogen-only `mbg+mhu`/`mfi+mhu` leaked `CH₄` from basal `AA/Vit=-0.05` trace** | **RESOLVED (traced & tightened)** | Step 9.10 | Exact uptake trace (`step10_t2_trace_and_tightened.tsv`): `mbg+mhu` **`0.0906` (`1.33%`)** from `cpd00054`/`cpd00033` and `mfi+mhu` **`0.1428` (`2.09%`)** from `cpd00054`/`cpd00084`/`cpd00033` (`mba+mac` `0.0000`). Tightening to **`AA/Vit = -0.005`** (and `0.0`) yields **`3/3 INFEASIBLE`, `CH₄=0.0000` (`14/14 PASS`)**, while all `4` winners remain feasible (`01536` `μ*=0.11155`, `01147` `0.10122`, `01532` `0.10074`, `00007` `0.05388`). |
| 9.9-1 | **`5` `KEEP_WITH_FLAG` members across the `9` Gate-2 consortia (`mvc` missing kinetics, `dpr` SRB caution, `metz` TYGS/no kinetics); `strict_KEEP` ≠ robustness** | **Quantified (`CCI_adj`)** | Step 9.10–9.11 | Flag-penalized `CCI_adj` (`step10_cci_flag_penalty_matrix.md` + `step11_loo_corrected_cci.tsv`): **`Pool A DIET`**: **`02154`** (`0.9097`, `-0.05`: `0.8597`, `0` SPOF, `1` flag `dpr`) & **`01536`** (`0.9094`, `-0.05`: `0.8594`, `SPOF=gme`, `1` flag `mvc`) virtually tied at `#1`; **`00615`** (`0` flags, `0.8350`) wins at `-0.10`. **`Pool A MIET`**: **`01532`** (`0` flags, `0` SPOF, `0.8586`) wins at `-0.05`/`-0.10`. |
| 9.11-1 | **Negative & floor-violating abundances in `step03_tier_a_all_3075.tsv` (`14` `< 0`, worst `mma:-1.339`, `25` `< 0.0499`) + mixed `FVA` schema (`CH4_flux` in `X_min/X_max`)** | **RESOLVED** | Step 9.11 | Re-solved all `25` with `GLPK(presolve=True, timeout=30s)` + hard primal validator (`0` negative, `0` bound viol; `25/25 FEASIBLE`); split `FVA` into `198` pure `[0,1]` fractions & `48` `CH4_flux` (`mmol/gDW/h`) rows (`step11_abundances_audit.txt`). |
| 9.11-2 | **Solver timeout conflated with `INFEASIBLE` (`132` TA + `6` LOO + `11` Stage 8.6)** | **PARTIAL (`2` `TIME_LIMIT` left after `9.12`)** | Step 9.11 → **9.12** | **Step 9.12 (`GLPK presolve=True, 120–180 s`):** resolved **`5/7`** more Tier A rows `FEASIBLE` in `7–11 s` (`02024, 02066, 02291, 02552, 02613`), leaving only **`2/3,075` (`0.065%`: `01793, 01978`)** honestly `TIME_LIMIT`. Also built **all `4` missing PyCoMo XMLs** (`20/20` 0-error, `582.4 MB`) & **`30` FVA rows** (`02154/00615/01955`). |
| 9.11-3 | **Misleading `PASS` labels & missing decision/reproducibility records (Stage 3 kept untouched per user)** | **RESOLVED (docs/status)** | Step 9.11 | Published `validation_status_matrix.{tsv,md}`, `config/decision_log.md`, `REPRODUCIBILITY.md`, `reproducibility_manifest.json`, `STAGE_03_TO_09_SHA256SUMS.txt` (`121` files). Updated `Stop-check C` → `STOP_CHECK_C_FAIL_STRICT_T1`, `GATE 2` → `CONDITIONAL_HOLD_PENDING_T1_AND_SAFETY`, `Stop-check B` → `PASS_WITH_DOCUMENTED_GAPS`. Stage 3 intentionally unmodified (`INCOMPLETE`). |

## Stage 9 (GATE 2) Status: **REPAIRED (`9.1–9.11`) | `Stop-check C`: `STOP_CHECK_C_FAIL_STRICT_T1` ([stop_check_C.txt](analysis/stop_check_C.txt)) | `GATE 2`: `CONDITIONAL_HOLD_PENDING_T1_AND_SAFETY` | `Stage 3`: `INCOMPLETE` (`3.2 VFDB` only)**

---

## Stage 10 (Optional) — Steps `10.1–10.5`: DIET Machinery, Structure & Competence Check

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 10.2-1 | **Local `colabfold_batch` / CUDA GPU unavailable; `36/132` proteins absent from AFDB & `10/132` have `mean pLDDT < 70`** | **GPU ColabFold later** | Documented (`PDF p. 19` cap) | All `10` `pLDDT < 70` PDBs excluded from Foldseek & geometry interpretation; `36` absent entries flagged `PENDING_GPU_COLABFOLD`; ALL competence calls **strictly capped at `partial`** per PDF p. 19. |
| 10.3-1 | **`1/62` new Foldseek API query failed with transient `URLError` (`gsu` `GS_RS11100`, non-shortlist reference)** | **RESOLVED (retry)** | Step 10.3 retry | Retried `gsu GS_RS11100` (`Q74AY9`): **`62/62` `FOLDSEEK_API_COMPLETE` (`0` errors, `16` reused + `62` new = `78` searched, `562` raw hits, `52` high-conf)**; `10.4` & `10.5` re-run (`6 partial, 2 unsupported`). |
| 10.4-1 | **AlphaFold2 does not place heme cofactors** | **No (AF2 limit)** | Labeled | Every `CA–CA` & `SG–SG` distance in `step10_04_cytochrome_metrics.tsv` is explicitly labeled **`INFERRED_FROM_AF2_MOTIF_COORDS_NO_HEME_PLACED`**; structure/motif count never equates to electrical conductivity. |
| 10.5-1 | **`mba` & `mcj` (and ref `mthr`) scored `'unsupported'` on bacterial PilA / multiheme folds** | **No (archaeal EET differs)** | Documented | Archaeal acceptors can use methanophenazine/membrane-redox EET instead of bacterial e-pili/multiheme cyt c; final DIET proof requires **Stage 12 Measurement 5**. |

## Stage 10 Status: **COMPLETE — `5/5` (`10.1–10.5`) `COMPLETE_CAPPED_AT_PARTIAL` (`8/8` shortlist graded: `6 partial`, `2 unsupported`; `gme/dpr/sfu` strong AFDB evidence)**

---

## Stage 11 — Steps `11.1–11.6`: Dynamic `dFBA`, Gas–Liquid `kLa` & COD Balance

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 11.1-1 | **`NR` Monod `Ks`/`v_max` defaults (`Ks=0.5 mM` VFA/EtOH/Ac, `5 µM` `H₂`) & `D=0.02 h⁻¹` vs real HRT `10–20 d` (`0.0021–0.0042 h⁻¹`)** | **Bench calibration (Stage 12)** | Swept (`11.5`) | Cited `109-DOI` values imported where published; `Ks/vmax/D` swept in `11.5` (**`CSTR_D_h1` is #1 driver: `52.84%`**). |
| 11.3-1 | **Pure `DIET` `dFBA` (`max Σ X_i μ_i`) lets `gme + mac/mcj` consume `Ac` (`5 → 0 mM`) and wash `dpr/sfu/mma` down in `CSTR` (`2/5`), leaving `Prop/But/EtOH` mostly untouched (`9.9/5.0/10.0 mM`)** | **Model-choice note** | Documented | Real contrast vs `SteadyCom` (forced `X_i ≥ 0.05`) and `MIET` (`01532` consumed `Prop/But/EtOH/Ac`, `5/5` CSTR persistence). Shows pure acetate-coupled `DIET` needs lower `D` or mixed `MIET+DIET` / biomass retention to hold `Prop/But` syntrophs! |
| 11.4-1 | **`R13_CTRL_METH_ONLY` (`mbg+mhu`, VFA/EtOH only) yielded `0.0710 mmol` (Batch) / `0.0299` (CSTR) `CH₄` (`0.18%` of active)** | **No (trace `AA/Vit`)** | Documented | Confirmed **`0.000 mM` `Prop/But/EtOH` consumed**; trace `CH₄` came strictly from `AA/Vit = -0.005` maintenance (`R11`/`R12` donors = `0.0000`). |
| 11.5-1 | **High `pH₂` spikes in `MIET` `Batch`/`CSTR` (`2,933–7,750 Pa`) and `R11` solo `sfu` (`91.6 kPa`)** | **Physics + `kLa`** | Documented | Shows why `H₂` scavenging / low-`pH₂` control matters; `DIET` `02154` stayed at **`1.01 Pa`** and suffered **`0.00%` drop** under `+500 Pa H₂` pulse (vs `MIET 01532` **`-15.6%`**!). |
| 11.6-1 | **Generic `1.42 gCOD/gDW` vs model-exact GEM biomass electron balance differs by `0.00–2.65%`** | **No (strain stoichiometry)** | Both reported | Exact model-derived `COD` closes to **`≤ 0.0004%`** and `C` closes to **`≤ 0.0003%`** across all `26` runs. |

## Stage 11 Status: **REMEDIATED (`11.1–11.8`) — `PASS_ALL_STRICT_CHECKS` (`57` sims: `PASS=55`, `TRACE_AA_NOTE=2`, `FAIL=0`; non-circular `COD ≤ 0.0273%`, `C ≤ 0.0065%`, `29/29` CSV, `4/4` executed `.ipynb` v2)**

### Stage 11b (`11.7–11.8`) Open Notes
- **`R05_MIET_01532` `Δt`-step sensitivity (`step07_convergence_study.md` + Stage 11c `step09_smooth_convergence.md`):** `R01_DIET_02154` converged cleanly (**`0.028%` `ΔCH₄` at `Δt = 1.0 h` vs `0.25 h`**). Replacing the Heaviside cutoff with a smooth Hill (`n=4`) attenuation factor in Stage 11c yielded **`20.569%`** vs sharp **`20.660%`** (`COD ≤ 0.0022%`, `R11 = 0.00000`), proving the gap comes primarily from **explicit LP–ODE operator splitting over fast `H₂` dynamics** — use **`Δt ≤ 0.25 h`** or quasi-steady `pH₂` closure for quantitative `MIET` calibration.
- **`CSTR` vs `Stage 9.7 FVA 0.95×μ*`:** **`6/21`** member fractions lie inside `0.95×μ*` (unforced `dFBA` at `D = 0.02 h⁻¹` vs fixed-growth `SteadyCom`).
- **Pure `DIET` `VFA_NO_AC` (`R01`, `Ac=0`):** only **`0.37350 mmol CH₄`** (`S_prop=9.886, S_but=5.000, S_etoh=10.000`), confirming `max Σ X_i μ_i` favors acetate-driven `gme+mac` unless syntrophs are retained or `MIET` runs alongside.
- **`R13a (AA=-0.005)`:** honestly flagged **`TRACE_AA_ONLY_NOT_ZERO_CH4`** (`0.07105 mmol`); **`R13b (AA=0.0)`** = **`0.00005 mmol` (`PASS_EXACT_ZERO`)**.

---

## Stage 12 — Steps `12.1–12.7`: Preliminary In-Silico Consortium Specification & Falsification Plan

| # | Limitation / Issue | Solvable later? | Solved in | How it is handled |
|---|---|---|---|---|
| 12.1-1 | **`ATCC/DSMZ` sourcing & `BSL-1` certificates pending** for all `14` active portfolio strains; **Stage 3 `3.1, 3.3–3.8` skipped** | **Yes (external/optional)** | Wet-lab prep (`R-03`, `R-04`) | Marked `PENDING_EXTERNAL_CERT` / `INCOMPLETE` in specification; `0` strict VFDB hits in `3.2`; `pae/smar/ppu/cgt/son` strictly excluded. |
| 12.4-1 | **`Pool_A_K5_02154`, `Pool_A_K3_00615`, and `Pool_A_K4_01955` outside Stage 9.7 top-8 FVA slate** (`12/40` member rows); `4/11` portfolio XMLs not yet exported | **RESOLVED (Stage 9.12)** | `step12_resolved/` + `manifest_v2` | Computed all **`30` missing FVA `0.95/0.90×μ*` rows** and exported all **`4` missing PyCoMo XMLs** (`20/20` 0-error, `582.4 MB`) — **`11/11` portfolio consortia complete**! |
| 12.6-1 | **Experimental calibration not yet performed** (no sensors, reactor data, or `mvc`/`metz` `Ks`/`μ_max`); `n=4` consortia in Meas. #7 forbids a p-value | **Wet lab only** | Bench Meas. `1–7` | Named strictly *"Preliminary in-silico consortium design, pending experimental calibration"* (`0` forbidden wording hits); Meas. #7 explicitly forbids p-value. |
| 12.7-1 | **Stages `03–12` remain uncommitted on disk** (`git HEAD = 8bff345`); `2` files changed vs old `STAGE_03_TO_09_SHA256SUMS.txt` (`config/pipeline_config.json`, `config/decision_log.md`); `0`-byte empty stub `code/stage03/stage03_step03_amr_diamond.py` left untouched | **User decision** | `STAGE_00_TO_12_SHA256SUMS.txt` | Old snapshot preserved untouched; expanded `v2` manifest hashes ALL non-empty `00–12` scripts, envs, `18` SBMLs, `18` MEMOTE HTMLs, `16` PyCoMo XMLs, `29` CSVs, `pipeline.html`, and Stage 12 deliverables; **no git commit/push executed**. |
| 12.8-1 | **Stage 12 v2 self-audit remediations (`P0–P2` all fixed)** | **RESOLVED** | Stage `12.1–12.7` v2 | Fixed `M5` dropped lookup (`11/11` match Stage 9), Meas. #6 `−mac` (`100.0%` vs `0.9037` mean `R`) + `30`-row table, regime-split `12.4` (`40/40` match, `0` `-0.0000`, `01532 H₂-pulse`), `01955` flag=`1`, `0/11` `mac+mcj`, `61/61` pairs, `19` risks (`R-17/18/19`), `02154/01955` Gate-2 addendum, `267` UNIQUE tagged rows, full replay cmds, `decision_log.md` `(Stages 00–12)`. |

## Stage 12 Status: **COMPLETE — `7/7` (`12.1–12.7`) `COMPLETE_PRELIMINARY_DESIGN_PENDING_CALIBRATION` ([specification](stages/12_spec/output/step05_specification/PRELIMINARY_IN_SILICO_CONSORTIUM_SPECIFICATION.md) · [7 bench tests](stages/12_spec/output/step06_falsification/step12_06_falsification_plan.md) · [audit](stages/12_spec/analysis/stage12_completion_audit.txt))**
