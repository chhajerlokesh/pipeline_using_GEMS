# DIET-SynCom Pipeline Flowchart (Top to Bottom)

This flowchart tracks every completed pipeline step from inputs to processing to outputs.

## Stage 0 — Step 0.1: Reaction & Enzyme Inventory

```mermaid
flowchart TD
    S01_TITLE["STAGE 0 - STEP 0.1: Reaction and Enzyme Inventory"]

    subgraph IN ["INPUTS (stages/00_modules/raw-data/)"]
        I1["Enzyme list.txt (57 lines, sections 1-6)"]
        I2["heat map 12.12.25.xlsx (Sheet1: 56 rows; Sheet2 and Sheet3 empty)"]
    end

    subgraph DO ["WHAT WAS DONE (code/stage00/stage00_step01_inventory.py)"]
        P1["1. Parse Enzyme list.txt line by line: sections 1-6, subgroups, raw EC numbers, and Alternative tags"]
        P2["2. Parse workbook Sheet1 via built-in Python zipfile and XML: columns A-C and Alternative columns I-J"]
        P3["3. Exclude workbook strain color scores and 7 Theoretical percentage summary rows"]
        P4["4. Keep raw EC strings verbatim; flag missing ECs, multi-EC entries, non-core riboflavin rows, candidate typo 1.17.19, and duplicate ECs"]
        P5["5. Combine both sources and compute source diff and exact counts"]
    end

    subgraph OUT ["OUTPUTS (stages/00_modules/)"]
        O1["output/step01_enzyme_list_parsed.csv (49 rows: 31 core, 6 alt, 12 no-EC/complex)"]
        O2["output/step01_workbook_enzymes_parsed.csv (40 rows: 34 core, 5 alt, 1 complex)"]
        O3["output/step01_combined_inventory.csv (89 rows combined, full traceability)"]
        O4["output/step01_reaction_list.md (substrate to CH4 overview and tables)"]
        O5["analysis/step01_source_audit.txt (counts, diff, duplicate checks)"]
    end

    NEXT["Proceed to Step 0.2 (Balance Reactions)"]

    S01_TITLE --> I1
    S01_TITLE --> I2
    I1 --> P1
    I2 --> P2
    P2 --> P3
    P1 --> P4
    P3 --> P4
    P4 --> P5
    P5 --> O1
    P5 --> O2
    P5 --> O3
    P5 --> O4
    P5 --> O5
    O3 --> NEXT
    O4 --> NEXT
    O5 --> NEXT
```

---

## Stage 0 — Step 0.2: Balanced Reaction Equations

```mermaid
flowchart TD
    S02_TITLE["STAGE 0 - STEP 0.2: Balanced Reaction Equations"]

    subgraph IN02 ["INPUTS"]
        I02_1["Step 0.1 reaction list (stages/00_modules/output/step01_reaction_list.md)"]
        I02_2["DIET-SynCom v3 Stage 0 reaction table (pages 4-5) and Buswell yields (page 22)"]
    end

    subgraph DO02 ["WHAT WAS DONE (code/stage00/stage00_step02_balance.py)"]
        P02_1["1. Encode chemical formulas (C, H, O, charge) for 11 species including e-"]
        P02_2["2. Write 10 stoichiometric equations (M1-M6b, DIET donor and acceptor half-reactions separate) plus non-flux M7"]
        P02_3["3. Verify dC = 0, dH = 0, dO = 0, and dCharge = 0 on both sides of every equation"]
        P02_4["4. Verify DIET electron cancellation (2 x R08 + R09 = R10) and MIET equivalence (2 x R03 + R05 = R10)"]
        P02_5["5. Cross-check 5 coupled Buswell CH4 yields (propionate 1.75, butyrate 2.50, ethanol 1.50, acetate 1.00)"]
    end

    subgraph OUT02 ["OUTPUTS (stages/00_modules/)"]
        O02_1["output/step02_balanced_reactions.tsv (11 rows, machine-verifiable TSV)"]
        O02_2["output/step02_balanced_reactions.md (human-readable balanced table and checks)"]
        O02_3["analysis/step02_balance_audit.txt (OVERALL STATUS: PASS)"]
    end

    NEXT02["Proceed to Step 0.3 (EC and KO Check)"]

    S02_TITLE --> I02_1
    S02_TITLE --> I02_2
    I02_1 --> P02_1
    I02_2 --> P02_1
    P02_1 --> P02_2
    P02_2 --> P02_3
    P02_3 --> P02_4
    P02_4 --> P02_5
    P02_5 --> O02_1
    P02_5 --> O02_2
    P02_5 --> O02_3
    O02_1 --> NEXT02
    O02_2 --> NEXT02
    O02_3 --> NEXT02
```

---

## Stage 0 — Step 0.3: EC Number & KO ID Verification (KEGG Live + Cached)

```mermaid
flowchart TD
    S03_TITLE["STAGE 0 - STEP 0.3: Cross-Check EC Numbers and Attach KO IDs"]

    subgraph IN03 ["INPUTS"]
        I03_1["Step 0.1 combined inventory (43 distinct raw EC tokens + 13 no-EC/complex rows)"]
        I03_2["3 PDF Stage 0 additions (6.2.1.1, 7.2.1.4, 1.8.98.1)"]
        I03_3["KEGG REST API (rest.kegg.jp; release enzyme 2026/11/30, ko 2026/12/25)"]
    end

    subgraph DO03 ["WHAT WAS DONE (code/stage00/stage00_step03_ec_ko_check.py)"]
        P03_1["1. Query /info/kegg, /get/ec, and /link/ko/ec (98 queries) and cache all raw responses locally"]
        P03_2["2. Inspect ENTRY Obsolete and NAME Transferred-to headers; follow transfer chains (auto-fetched 1.2.7.4, 1.2.7.12, 7.1.1.8)"]
        P03_3["3. Apply documented typo fix 1.17.19 to 1.17.1.9"]
        P03_4["4. Merge workbook duplicates (2.5.1.9 and 2.3.1.184) and attach KO IDs to 59 unique enzyme rows"]
        P03_5["5. Flag 0-KO ECs (1.2.99.6 and 1.3.1.109), 13 no-EC rows, and pending MetaCyc manual spot-checks"]
    end

    subgraph OUT03 ["OUTPUTS (stages/00_modules/)"]
        O03_1["raw-data/kegg_cache/ (98 cached files) and raw-data/metacyc_cache/ (50 cached XML files)"]
        O03_2["output/step03_ec_verification_kegg_metacyc.tsv (49/49 ECs agreed across KEGG and MetaCyc 30.1)"]
        O03_3["output/step03_enzyme_ec_ko_mapping.tsv (59 de-duplicated enzyme rows)"]
        O03_4["output/step03_ec_ko_report.md (corrections, transfers, and full table)"]
        O03_5["analysis/step03_kegg_audit.txt and analysis/step03_metacyc_audit.txt"]
    end

    NEXT03["Proceed to Step 0.4 (Lock Module IDs M1-M7)"]

    S03_TITLE --> I03_1
    S03_TITLE --> I03_2
    S03_TITLE --> I03_3
    I03_1 --> P03_1
    I03_2 --> P03_1
    I03_3 --> P03_1
    P03_1 --> P03_2
    P03_2 --> P03_3
    P03_3 --> P03_4
    P03_4 --> P03_5
    P03_5 --> O03_1
    P03_5 --> O03_2
    P03_5 --> O03_3
    P03_5 --> O03_4
    P03_5 --> O03_5
    O03_2 --> NEXT03
    O03_3 --> NEXT03
    O03_4 --> NEXT03
```

---

## Stage 0 — Step 0.4: Lock Fixed Module IDs (M1–M7)

```mermaid
flowchart TD
    S04_TITLE["STAGE 0 - STEP 0.4: Lock Fixed Module IDs (M1-M7 with M6a and M6b)"]

    subgraph IN04 ["INPUTS"]
        I04_1["Step 0.2 balanced reactions (step02_balanced_reactions.tsv, 11 entries)"]
        I04_2["Step 0.3 KEGG + MetaCyc 30.1 verified ECs (step03_ec_verification_kegg_metacyc.tsv)"]
    end

    subgraph DO04 ["WHAT WAS DONE (code/stage00/stage00_step04_lock_modules.py)"]
        P04_1["1. Lock 8 immutable module IDs: M1, M2, M3, M4, M5, M6a, M6b, M7"]
        P04_2["2. Map 11/11 Step 0.2 reactions to exactly one module ID (0 unmapped, 0 duplicates)"]
        P04_3["3. Assign 43/43 verified current ECs to modules (6 shared across modules as expected)"]
        P04_4["4. Explicitly exclude mislabeled EC 1.2.99.6 and isolate optional M3 riboflavin ECs (3.5.4.25, 2.5.1.9)"]
        P04_5["5. Preserve non-EC items per module for Step 0.5 / Stage 2.4 / Stage 3.6"]
    end

    subgraph OUT04 ["OUTPUTS (stages/00_modules/)"]
        O04_1["output/step04_locked_modules.tsv (8 locked module rows + verified KO pools)"]
        O04_2["output/step04_locked_modules.md (human-readable registry)"]
        O04_3["analysis/step04_module_lock_audit.txt (OVERALL STATUS: PASS)"]
    end

    NEXT04["Proceed to Step 0.5 (Define Marker Sets R_m)"]

    S04_TITLE --> I04_1
    S04_TITLE --> I04_2
    I04_1 --> P04_1
    I04_2 --> P04_1
    P04_1 --> P04_2
    P04_2 --> P04_3
    P04_3 --> P04_4
    P04_4 --> P04_5
    P04_5 --> O04_1
    P04_5 --> O04_2
    P04_5 --> O04_3
    O04_1 --> NEXT04
    O04_2 --> NEXT04
    O04_3 --> NEXT04
```

---

## Stage 0 — Step 0.5: Marker Sets (`R_m`) with `AND` / `OR` Logic

```mermaid
flowchart TD
    S05_TITLE["STAGE 0 - STEP 0.5: Define Marker Sets R_m per Locked Module"]

    subgraph IN05 ["INPUTS"]
        I05_1["Step 0.3 KEGG + MetaCyc verified EC-KO map (step03_ec_verification_kegg_metacyc.tsv)"]
        I05_2["Step 0.4 locked module IDs (step04_locked_modules.tsv)"]
        I05_3["Workbook alternative enzyme rules (Sheet1 cols I-J) and PDF Stage 0/2 notes"]
    end

    subgraph DO05 ["WHAT WAS DONE (code/stage00/stage00_step05_marker_sets.py)"]
        P05_1["1. Define 35 required marker slots across M1-M7 (M1=5, M2=5, M3=5, M4=8, M5=4, M6a=3, M6b=4, M7=1)"]
        P05_2["2. Encode workbook alternatives as explicit OR / AND logic rules"]
        P05_3["3. Isolate 2 optional riboflavin markers (3.5.4.25, 2.5.1.9) outside |R_M3|"]
        P05_4["4. Exclude mislabeled EC 1.2.99.6 and handle 0-KO EC 1.3.1.109 via subunit KOs"]
        P05_5["5. Flag 1.8.98.1 HdrDE vs HdrABC and M6a 2/3=0.667 rounding edge case for Stage 2"]
    end

    subgraph OUT05 ["OUTPUTS (stages/00_modules/)"]
        O05_1["output/step05_marker_sets.tsv (37 rows: 35 required + 2 optional)"]
        O05_2["output/step05_marker_set_summary.tsv (|R_m| and 0.67 partial hit cutoffs)"]
        O05_3["output/step05_marker_sets.md (human-readable marker table and curations)"]
        O05_4["analysis/step05_marker_set_audit.txt (OVERALL STATUS: PASS)"]
    end

    NEXT05["Proceed to Step 0.6 (Record Verbatim Membership Rule)"]

    S05_TITLE --> I05_1
    S05_TITLE --> I05_2
    S05_TITLE --> I05_3
    I05_1 --> P05_1
    I05_2 --> P05_1
    I05_3 --> P05_2
    P05_1 --> P05_2
    P05_2 --> P05_3
    P05_3 --> P05_4
    P05_4 --> P05_5
    P05_5 --> O05_1
    P05_5 --> O05_2
    P05_5 --> O05_3
    P05_5 --> O05_4
    O05_1 --> NEXT05
    O05_2 --> NEXT05
    O05_3 --> NEXT05
```

---

## Stage 0 — Step 0.6: Verbatim Membership Rule in Table Header

```mermaid
flowchart TD
    S06_TITLE["STAGE 0 - STEP 0.6: Record Verbatim Many-to-Many Membership Rule"]

    subgraph IN06 ["INPUTS"]
        I06_1["DIET-SynCom v3 PDF page 1: The core rule (6 verbatim bullets)"]
        I06_2["Step 0.4 locked modules (step04_locked_modules.tsv)"]
        I06_3["Step 0.5 marker sets (step05_marker_sets.tsv and summary)"]
    end

    subgraph DO06 ["WHAT WAS DONE (code/stage00/stage00_step06_membership_rule.py)"]
        P06_1["1. Embed verbatim 6-line membership rule into CSV comment header and Markdown header"]
        P06_2["2. Merge balanced equations, current ECs, |R_m|, and AND/OR marker logic into one master table"]
        P06_3["3. Programmatically verify all 9 key verbatim clauses are intact"]
    end

    subgraph OUT06 ["OUTPUTS (stages/00_modules/)"]
        O06_1["output/step06_membership_rule_verbatim.md (standalone rule for Stage 9 / Gate 2)"]
        O06_2["output/step06_module_table_with_rule_header.csv (8 rows + verbatim header)"]
        O06_3["output/step06_module_table_with_rule_header.md (8 rows + verbatim header)"]
        O06_4["analysis/step06_rule_audit.txt (OVERALL STATUS: PASS)"]
    end

    NEXT06["Proceed to Step 0.7 (Keep Both Transfer Scenarios Active)"]

    S06_TITLE --> I06_1
    S06_TITLE --> I06_2
    S06_TITLE --> I06_3
    I06_1 --> P06_1
    I06_2 --> P06_2
    I06_3 --> P06_2
    P06_1 --> P06_3
    P06_2 --> P06_3
    P06_3 --> O06_1
    P06_3 --> O06_2
    P06_3 --> O06_3
    P06_3 --> O06_4
    O06_2 --> NEXT06
    O06_3 --> NEXT06
```

---

## Stage 0 — Step 0.7: Active Electron-Transfer Scenarios (MIET & DIET)

```mermaid
flowchart TD
    S07_TITLE["STAGE 0 - STEP 0.7: Keep Both Transfer Scenarios Active (STAGE 0 COMPLETE)"]

    subgraph IN07 ["INPUTS"]
        I07_1["Step 0.2 balanced reactions (R07, R08, R09, R10)"]
        I07_2["Step 0.6 master module table (M6a and M6b)"]
    end

    subgraph DO07 ["WHAT WAS DONE (code/stage00/stage00_step07_transfer_scenarios.py)"]
        P07_1["1. Confirm M6a (MIET, H2/formate) and M6b (DIET, conductive) BOTH stay ACTIVE"]
        P07_2["2. Document Stage 8.2 GEM exchange coupling and Stage 8.4 eQuilibrator checks per mode"]
        P07_3["3. Run final Stage 0 end-to-end audit (15/15 deliverables present across Steps 0.1-0.7)"]
    end

    subgraph OUT07 ["OUTPUTS (stages/00_modules/)"]
        O07_1["output/step07_transfer_scenarios.tsv (MIET + DIET config table)"]
        O07_2["output/step07_transfer_scenarios.md (scenario summary and verdicts)"]
        O07_3["analysis/step07_stage0_completion_audit.txt (STAGE 0: COMPLETE - PASS)"]
    end

    NEXT07["Proceed to Stage 1 (Resolve 27 genomes)"]

    S07_TITLE --> I07_1
    S07_TITLE --> I07_2
    I07_1 --> P07_1
    I07_2 --> P07_1
    P07_1 --> P07_2
    P07_2 --> P07_3
    P07_3 --> O07_1
    P07_3 --> O07_2
    P07_3 --> O07_3
    O07_1 --> NEXT07
    O07_3 --> NEXT07
```

---

## Stage 1 — Step 1.1: Genome Inventory & Exact Assembly Statistics

```mermaid
flowchart TD
    S11_TITLE["STAGE 1 - STEP 1.1: Genome Inventory and Assembly Stats (27 Genomes)"]

    subgraph IN11 ["INPUTS (stages/01_genomes/raw-data/)"]
        I11_1["genome_data/*.fna (27 complete/near-complete FASTA files, 36 contigs)"]
        I11_2["Micro - organisms with KEGG Code.txt (27 code-to-name rows)"]
    end

    subgraph DO11 ["WHAT WAS DONE (code/stage01/stage01_step01_inventory.py)"]
        P11_1["1. Parse all 27 FASTA files and 36 contigs (headers, accessions, lengths)"]
        P11_2["2. Compute exact total bp/Mb, N50, L50, N90, GC%, N-count, and IUPAC ambiguous bases"]
        P11_3["3. Cross-check codes and names against KEGG code list (map refr -> rfr)"]
        P11_4["4. Flag name mismatches, typos, and ambiguous bases for Step 1.7"]
    end

    subgraph OUT11 ["OUTPUTS (stages/01_genomes/)"]
        O11_1["output/step01_genome_inventory.tsv (27 rows, exact stats + flags)"]
        O11_2["output/step01_contig_headers.tsv (36 per-contig rows)"]
        O11_3["output/step01_genome_inventory.md (human-readable table)"]
        O11_4["analysis/step01_inventory_audit.txt (COMPLETE - PASS)"]
    end

    NEXT11["Proceed to Step 1.2 (official QUAST 5.3.0)"]

    S11_TITLE --> I11_1
    S11_TITLE --> I11_2
    I11_1 --> P11_1
    I11_2 --> P11_3
    P11_1 --> P11_2
    P11_2 --> P11_3
    P11_3 --> P11_4
    P11_4 --> O11_1
    P11_4 --> O11_2
    P11_4 --> O11_3
    P11_4 --> O11_4
    O11_1 --> NEXT11
    O11_4 --> NEXT11
```

---

## Stage 1 — Step 1.2: Assembly Quality (Official QUAST 5.3.0)

```mermaid
flowchart TD
    S12_TITLE["STAGE 1 - STEP 1.2: Assembly Quality (QUAST 5.3.0 via Docker)"]

    subgraph IN12 ["INPUTS"]
        I12_1["stages/01_genomes/raw-data/genome_data/*.fna (27 FASTAs)"]
        I12_2["Container: quay.io/biocontainers/quast:5.3.0--py313pl5321h5ca1c30_2"]
    end

    subgraph DO12 ["WHAT WAS DONE (code/stage01/stage01_step02_quast.sh)"]
        P12_1["1. Run quast.py --threads 4 across all 27 FASTA assemblies (5.5 s, 0 warnings, 0 errors)"]
        P12_2["2. Cross-check 189 numeric metrics (27 x 7) against Step 1.1: 0 mismatches"]
    end

    subgraph OUT12 ["OUTPUTS (stages/01_genomes/)"]
        O12_1["output/step02_quast/transposed_report.tsv and report.tsv"]
        O12_2["output/step02_quast/report.html and quast.log"]
        O12_3["analysis/step02_quast_audit.txt (OVERALL STATUS: PASS)"]
    end

    NEXT12["Proceed to Step 1.3 (CheckM2 1.1.0)"]

    S12_TITLE --> I12_1
    S12_TITLE --> I12_2
    I12_1 --> P12_1
    I12_2 --> P12_1
    P12_1 --> P12_2
    P12_2 --> O12_1
    P12_2 --> O12_2
    P12_2 --> O12_3
    O12_1 --> NEXT12
    O12_3 --> NEXT12
```

---

## Stage 1 — Step 1.3: Completeness & Contamination (CheckM2 1.1.0)

```mermaid
flowchart TD
    S13_TITLE["STAGE 1 - STEP 1.3: CheckM2 1.1.0 Quality Check (27/27 PASS)"]

    subgraph IN13 ["INPUTS"]
        I13_1["stages/01_genomes/raw-data/genome_data/*.fna (27 FASTAs)"]
        I13_2["CheckM2 UniRef100 KO DB (databases/checkm2/, MD5 verified)"]
        I13_3["Container: quay.io/biocontainers/checkm2:1.1.0--pyhdfd78af_3"]
    end

    subgraph DO13 ["WHAT WAS DONE (code/stage01/stage01_step03_checkm2.sh)"]
        P13_1["1. Download + MD5 verify CheckM2 DB (gitignored databases/checkm2/)"]
        P13_2["2. Run checkm2 predict --threads 2 --lowmem (~30 min under amd64 emulation)"]
        P13_3["3. Merge Steps 1.1, 1.2, and 1.3 into one 27-row QC table and audit flags"]
    end

    subgraph OUT13 ["OUTPUTS (stages/01_genomes/)"]
        O13_1["output/step03_checkm2/quality_report.tsv (99.02-100.00% comp, 0.00-4.99% contam)"]
        O13_2["output/step03_qc_merged.tsv and step03_qc_merged.md (27/27 PASS; 1 borderline sfu 4.99%)"]
        O13_3["analysis/step03_checkm2_audit.txt (PASS with caveats logged)"]
    end

    NEXT13["Proceed to Step 1.4 (NCBI + GTDB REST API)"]

    S13_TITLE --> I13_1
    S13_TITLE --> I13_2
    S13_TITLE --> I13_3
    I13_1 --> P13_1
    I13_2 --> P13_1
    I13_3 --> P13_1
    P13_1 --> P13_2
    P13_2 --> P13_3
    P13_3 --> O13_1
    P13_3 --> O13_2
    P13_3 --> O13_3
    O13_2 --> NEXT13
    O13_3 --> NEXT13
```

---

## Stage 1 — Step 1.4: Taxonomy & Domain Placement (NCBI E-utilities + GTDB REST API)

```mermaid
flowchart TD
    S14_TITLE["STAGE 1 - STEP 1.4: Taxonomy and Domain Placement (27/27 PASS)"]

    subgraph IN14 ["INPUTS"]
        I14_1["step03_qc_merged.tsv (27 primary nuccore accessions + local CheckM2)"]
        I14_2["NCBI E-utilities (elink/esummary) and GTDB REST API"]
    end

    subgraph DO14 ["WHAT WAS DONE (code/stage01/stage01_step04_gtdb_api.py)"]
        P14_1["1. Map 27/27 nuccore accessions to NCBI Assembly (GCF_/GCA_), TaxID, and type status"]
        P14_2["2. Query GTDB /genome/{acc}/card and cache all raw JSONs locally"]
        P14_3["3. Verify domain split (15 Bacteria, 12 Archaea), 0 bp diff on all 27, and cross-check sfu CheckM2 (4.99% vs 4.92%)"]
    end

    subgraph OUT14 ["OUTPUTS (stages/01_genomes/)"]
        O14_1["raw-data/gtdb_ncbi_cache/ (cached JSON + UTC metadata)"]
        O14_2["output/step04_taxonomy_gtdb_ncbi.tsv and .md (27 rows)"]
        O14_3["analysis/step04_gtdb_api_audit.txt (OVERALL STATUS: PASS)"]
    end

    NEXT14["Proceed to Step 1.5 (FastANI 1.34)"]

    S14_TITLE --> I14_1
    S14_TITLE --> I14_2
    I14_1 --> P14_1
    I14_2 --> P14_1
    P14_1 --> P14_2
    P14_2 --> P14_3
    P14_3 --> O14_1
    P14_3 --> O14_2
    P14_3 --> O14_3
    O14_2 --> NEXT14
    O14_3 --> NEXT14
```

---

## Stage 1 — Step 1.5: Average Nucleotide Identity (FastANI 1.34)

```mermaid
flowchart TD
    S15_TITLE["STAGE 1 - STEP 1.5: Average Nucleotide Identity (FastANI 1.34 via Docker)"]

    subgraph IN15 ["INPUTS"]
        I15_1["27 query genomes (21 already GTDB species representatives = 100% self-rep)"]
        I15_2["5 downloaded GTDB representative FASTAs (mfi, mth, pae, ppu, smar; 22.4 MB)"]
        I15_3["Container: quay.io/biocontainers/fastani:1.34--hb66fcc3_7"]
    end

    subgraph DO15 ["WHAT WAS DONE (code/stage01/stage01_step05_fastani.sh)"]
        P15_1["1. Run FastANI on 5 non-representative genomes vs GTDB reps (98.41-99.96% PASS)"]
        P15_2["2. Test unnamed cluster metz vs mth type strain (NA_BELOW_80)"]
    end

    subgraph OUT15 ["OUTPUTS (stages/01_genomes/)"]
        O15_1["output/step05_fastani/pairs.tsv and fastani_results.tsv (6 pairs)"]
        O15_2["analysis/step05_fastani_audit.txt (26/27 PASS; metz routed to Step 1.6)"]
    end

    NEXT15["Proceed to Step 1.6 (TYGS screening)"]

    S15_TITLE --> I15_1
    S15_TITLE --> I15_2
    S15_TITLE --> I15_3
    I15_1 --> P15_1
    I15_2 --> P15_1
    I15_3 --> P15_1
    P15_1 --> P15_2
    P15_2 --> O15_1
    P15_2 --> O15_2
    O15_1 --> NEXT15
    O15_2 --> NEXT15
```

---

## Stage 1 — Step 1.6: Digital DNA–DNA Hybridisation Screening (TYGS)

```mermaid
flowchart TD
    S16_TITLE["STAGE 1 - STEP 1.6: TYGS (dDDH) Screening for Failed FastANI Strains"]

    subgraph IN16 ["INPUTS"]
        I16_1["step05_fastani/fastani_results.tsv and GTDB species designations"]
    end

    subgraph DO16 ["WHAT WAS DONE (code/stage01/stage01_step07_reconcile.py)"]
        P16_1["1. Exclude 26/27 passing strains from TYGS requirement"]
        P16_2["2. Flag metz (GCA_003584625.1, <80% ANI vs mth) as PENDING_TYGS_WEB (no fabricated dDDH)"]
    end

    subgraph OUT16 ["OUTPUTS (stages/01_genomes/)"]
        O16_1["output/step06_tygs_candidates.tsv (1 row: metz)"]
        O16_2["analysis/step06_tygs_audit.txt (LOGGED_PENDING_OPTIONAL_WEB_RUN)"]
    end

    NEXT16["Proceed to Step 1.7 (Reconcile names and codes)"]

    S16_TITLE --> I16_1
    I16_1 --> P16_1
    P16_1 --> P16_2
    P16_2 --> O16_1
    P16_2 --> O16_2
    O16_1 --> NEXT16
    O16_2 --> NEXT16
```

---

## Stage 1 — Step 1.7: Reconcile Names, Codes & Master 27-Row Inventory (STAGE 1 COMPLETE)

```mermaid
flowchart TD
    S17_TITLE["STAGE 1 - STEP 1.7: Master Genome Inventory Reconciliation"]

    subgraph IN17 ["INPUTS"]
        I17_1["step03_qc_merged.tsv (1.1-1.3 QC)"]
        I17_2["step04_taxonomy_gtdb_ncbi.tsv (1.4 taxonomy)"]
        I17_3["step05_fastani/fastani_results.tsv (1.5 ANI)"]
    end

    subgraph DO17 ["WHAT WAS DONE (code/stage01/stage01_step07_reconcile.py)"]
        P17_1["1. Lock 27 unique canonical codes (refr->rfr) and reconciled names (mcj, mthr, ckl)"]
        P17_2["2. Retain GTDB reclassification notes side-by-side (ppu, smar, ckl, metz) and sfu 4.99% note"]
        P17_3["3. Assign annotation/model route per strain (15 bacterial, 12 archaeal)"]
    end

    subgraph OUT17 ["OUTPUTS (stages/01_genomes/)"]
        O17_1["output/step07_master_genome_inventory.tsv and .md (27-row master table)"]
        O17_2["analysis/step07_stage1_completion_audit.txt (STAGE 1 COMPLETE - PASS)"]
    end

    NEXT17["Proceed to Stage 2 (Annotate, KO map, ET motif screens)"]

    S17_TITLE --> I17_1
    S17_TITLE --> I17_2
    S17_TITLE --> I17_3
    I17_1 --> P17_1
    I17_2 --> P17_1
    I17_3 --> P17_1
    P17_1 --> P17_2
    P17_2 --> P17_3
    P17_3 --> O17_1
    P17_3 --> O17_2
    O17_1 --> NEXT17
    O17_2 --> NEXT17
```

---

## Stage 2 — Step 2.1: Genome Annotation (NCBI PGAP + Prodigal Comparison)

```mermaid
flowchart TD
    S21_TITLE["STAGE 2 - STEP 2.1: Gene Prediction and Naming (27/27 PASS)"]

    subgraph IN21 ["INPUTS"]
        I21_1["step04_taxonomy_gtdb_ncbi.tsv (NCBI FTP paths)"]
        I21_2["step07_master_genome_inventory.tsv (15 Bacteria, 12 Archaea)"]
        I21_3["Stage 1 Prodigal .faa files (27 genomes from CheckM2)"]
    end

    subgraph DO21 ["WHAT WAS DONE (code/stage02/stage02_step01_pgap_and_prodigal.py)"]
        P21_1["1. Download official NCBI PGAP/GenBank .faa, .gff3, and .gbff for all 27 assemblies"]
        P21_2["2. Symlink and compare Prodigal CDS counts for all 27 genomes (12/12 Archaea paired)"]
        P21_3["3. Compute protein count, hypothetical %, and DIAMOND M4/M5 recovery: 12/12 Archaea tied PGAP==Prodigal"]
    end

    subgraph OUT21 ["OUTPUTS (stages/02_capability/)"]
        O21_1["output/step01_annotations/pgap/ (27 .faa, .gff3, .gbff — gitignored)"]
        O21_2["output/step01_annotation_summary.tsv and .md (27 rows)"]
        O21_3["output/step01_pgap_vs_prodigal_archaea_markers.tsv (12/12 tied) and analysis/step01_annotation_audit.txt"]
    end

    NEXT21["Proceed to Step 2.2 (KO assignment)"]

    S21_TITLE --> I21_1
    S21_TITLE --> I21_2
    S21_TITLE --> I21_3
    I21_1 --> P21_1
    I21_2 --> P21_1
    I21_3 --> P21_2
    P21_1 --> P21_3
    P21_2 --> P21_3
    P21_3 --> O21_1
    P21_3 --> O21_2
    P21_3 --> O21_3
    O21_2 --> NEXT21
    O21_3 --> NEXT21
```

---

## Stage 2 — Step 2.2: Whole-Genome Gene → KO Assignment (`KEGG link/ko` Mapper)

```mermaid
flowchart TD
    S22_TITLE["STAGE 2 - STEP 2.2: Whole-Genome KO Assignment (27/27 Mapped)"]

    subgraph IN22 ["INPUTS"]
        I22_1["step07_master_genome_inventory.tsv (27 strain codes)"]
        I22_2["KEGG REST API /info and /link/ko (all 27 are KEGG reference genomes)"]
        I22_3["databases/kofamscan/ko_list (28,560 entries downloaded)"]
    end

    subgraph DO22 ["WHAT WAS DONE (code/stage02/stage02_step02_kegg_ko_mapper.py)"]
        P22_1["1. Sample KofamScan profiles.tar.gz speed (237 KB/s, ~2 h) -> pivot to KEGG link/ko API"]
        P22_2["2. Fetch and cache 50,468 gene->KO pairs across all 27 genomes (mapper TSV format)"]
        P22_3["3. Audit KEGG strain vs local FASTA deposit (21 exact/synonym; 6 diff-strain flagged)"]
    end

    subgraph OUT22 ["OUTPUTS (stages/02_capability/)"]
        O22_1["raw-data/kegg_org_ko_cache/ (cached raw KEGG responses)"]
        O22_2["output/step02_ko_assignment/*.mapper.tsv (27 files, 50,468 pairs)"]
        O22_3["output/step02_ko_summary.tsv and .md (strain match audit)"]
        O22_4["analysis/step02_ko_assignment_audit.txt (PASS_WITH_CAVEATS)"]
    end

    NEXT22["Proceed to Step 2.3 (Confirm marker KO dictionary)"]

    S22_TITLE --> I22_1
    S22_TITLE --> I22_2
    S22_TITLE --> I22_3
    I22_1 --> P22_2
    I22_2 --> P22_1
    P22_1 --> P22_2
    P22_2 --> P22_3
    P22_3 --> O22_1
    P22_3 --> O22_2
    P22_3 --> O22_3
    P22_3 --> O22_4
    O22_2 --> NEXT22
    O22_4 --> NEXT22
```

---

## Stage 2 — Step 2.3: Confirm KO IDs for Stage 0 ECs & PDF Marker Table

```mermaid
flowchart TD
    S23_TITLE["STAGE 2 - STEP 2.3: Confirmed Marker KO Dictionary (220/220 PASS)"]

    subgraph IN23 ["INPUTS"]
        I23_1["Stage 0 step05_marker_sets.tsv (201 KOs from verified ECs)"]
        I23_2["PDF Stage 2 starting table (19 extra KOs: HdrABC, EtfAB, PilA, Rnf, Cdh, Frd, Hyd)"]
        I23_3["KEGG REST API batch /get/ko (cached offline)"]
    end

    subgraph DO23 ["WHAT WAS DONE (code/stage02/stage02_step03_confirm_kos.py)"]
        P23_1["1. Batch-fetch all 220 unique marker KOs from KEGG and cache raw responses"]
        P23_2["2. Verify 220/220 active symbols and definitions (0 missing)"]
        P23_3["3. Deep pass: confirm 7 extra PDF starting-table KOs (crt, hbd, maeB, ehbA, hoxF, sdiA, bjaI; dropped K19816)"]
    end

    subgraph OUT23 ["OUTPUTS (stages/02_capability/)"]
        O23_1["raw-data/kegg_ko_cache/ (cached batch responses)"]
        O23_2["output/step03_confirmed_marker_kos.tsv (220) and _extended.tsv (227 rows)"]
        O23_3["output/step03_marker_ko_list.txt (220 KO IDs)"]
        O23_4["analysis/step03_ko_lookup_audit.txt (OVERALL STATUS: PASS)"]
    end

    NEXT23["Proceed to Step 2.4 (Electron-transfer and motif screens)"]

    S23_TITLE --> I23_1
    S23_TITLE --> I23_2
    S23_TITLE --> I23_3
    I23_1 --> P23_1
    I23_2 --> P23_1
    I23_3 --> P23_1
    P23_1 --> P23_2
    P23_2 --> P23_3
    P23_3 --> O23_1
    P23_3 --> O23_2
    P23_3 --> O23_3
    P23_3 --> O23_4
    O23_2 --> NEXT23
    O23_4 --> NEXT23
```

---

## Stage 2 — Step 2.4: Electron-Transfer & Motif Screens (All 27 Proteomes)

```mermaid
flowchart TD
    S24_TITLE["STAGE 2 - STEP 2.4: Electron-Transfer and Motif Screens (1,171 Hits)"]

    subgraph IN24 ["INPUTS"]
        I24_1["27 NCBI PGAP protein FASTAs (.faa) and matching GFF3 locus-tag maps"]
        I24_2["step07_master_genome_inventory.tsv"]
    end

    subgraph DO24 ["WHAT WAS DONE (code/stage02/stage02_step04_et_screens.py)"]
        P24_1["1. Map every protein_id to its real genomic locus_tag via GFF3"]
        P24_2["2. Count exact CxxCH motifs per protein (234 hits >=3; gsu=53, gme=41, rfr=16, son=11 >=5)"]
        P24_3["3. Screen 40-160 aa aromatic-rich (>=9% F+W+Y) PilA/prepilin candidates (41 hits)"]
        P24_4["4. Run real DIAMOND 2.2.9 blastp --sensitive vs 87 curated UniProt ET/M1/M4/M5 refs (2,693 hits; 237 clean DIET)"]
        P24_5["5. Flag 30 hypothetical proteins with CxxCH>=2 for Step 2.5 AlphaFold DB / ColabFold"]
    end

    subgraph OUT24 ["OUTPUTS (stages/02_capability/)"]
        O24_1["output/step04_et_screens/electron_transfer_screen_all_hits.tsv (1,171) + diamond_diet_homologs.tsv (237)"]
        O24_2["output/step04_et_screens/multiheme_cxxch_candidates.tsv (234 hits)"]
        O24_3["output/step04_et_screens/pila_aromatic_candidates.tsv (41 hits)"]
        O24_4["output/step04_et_screens/et_screen_strain_summary.tsv and .md (27 strains)"]
        O24_5["analysis/step04_et_screens_audit.txt (OVERALL STATUS: PASS)"]
    end

    NEXT24["Proceed to Step 2.5 (Hypothetical ET candidates for ColabFold)"]

    S24_TITLE --> I24_1
    S24_TITLE --> I24_2
    I24_1 --> P24_1
    I24_2 --> P24_1
    P24_1 --> P24_2
    P24_1 --> P24_3
    P24_1 --> P24_4
    P24_2 --> P24_5
    P24_2 --> O24_2
    P24_3 --> O24_3
    P24_4 --> O24_1
    P24_5 --> O24_4
    P24_5 --> O24_5
    O24_4 --> NEXT24
    O24_5 --> NEXT24
```

---

## Stage 2 — Step 2.5: Hypothetical ET Candidate Selection for ColabFold

```mermaid
flowchart TD
    S25_TITLE["STAGE 2 - STEP 2.5: Hypothetical ET Candidate Selection (Optional GPU)"]

    subgraph IN25 ["INPUTS"]
        I25_1["27 PGAP .faa and .gff3 files (Step 2.1)"]
        I25_2["Step 2.4 ET screen hits and CxxCH>=2 hypotheticals"]
    end

    subgraph DO25 ["WHAT WAS DONE (code/stage02/stage02_step05_select_hypotheticals.py)"]
        P25_1["1. Build exact GFF3 CDS order to find hypotheticals within +-2 genes of ET hits"]
        P25_2["2. Stratify into Tier 1 (CxxCH>=2 + ET neighbor: 13; CxxCH>=2 only: 17) and Tier 2 (neighbor only: 405)"]
        P25_3["3. Retrieve 28/30 real AlphaFold DB PDBs (26 mean pLDDT>=70; 2 <70 skipped; 2 pending GPU ColabFold)"]
    end

    subgraph OUT25 ["OUTPUTS (stages/02_capability/)"]
        O25_1["output/step05_colabfold/step05_colabfold_candidates.tsv (435) + step05_alphafold_db_results.tsv (30)"]
        O25_2["output/step05_colabfold/alphafold_pdbs/ (28 PDBs, gitignored) + colabfold_priority_cxxch.faa"]
        O25_3["output/step05_colabfold/step05_colabfold_status.md"]
        O25_4["analysis/step05_colabfold_audit.txt (28/30 AFDB; 2 PENDING_GPU_COLABFOLD)"]
    end

    NEXT25["Proceed to Step 2.6 (Foldseek queue preparation)"]

    S25_TITLE --> I25_1
    S25_TITLE --> I25_2
    I25_1 --> P25_1
    I25_2 --> P25_1
    P25_1 --> P25_2
    P25_2 --> P25_3
    P25_3 --> O25_1
    P25_3 --> O25_2
    P25_3 --> O25_3
    P25_3 --> O25_4
    O25_1 --> NEXT25
    O25_2 --> NEXT25
    O25_4 --> NEXT25
```

---

## Stage 2 — Step 2.6: Foldseek Structural Search Queue Preparation

```mermaid
flowchart TD
    S26_TITLE["STAGE 2 - STEP 2.6: Foldseek Structural Search Queue (Optional)"]

    subgraph IN26 ["INPUTS"]
        I26_1["step05_colabfold/step05_colabfold_candidates.tsv (30 Tier-1 entries)"]
    end

    subgraph DO26 ["WHAT WAS DONE (code/stage02/stage02_step06_foldseek_prep.py)"]
        P26_1["1. Rank 30 Tier-1 candidates (13 CxxCH>=2 + ET neighbor first, 17 CxxCH>=2 second)"]
        P26_2["2. Submit all 26 pLDDT>=70 AlphaFold DB PDBs live to Foldseek API (pdb100 + afdb_swissprot)"]
        P26_3["3. Recover real hits incl. OmcB (3e-21), OmcZ (2e-17), OmcE (1e-11), DHC2 (3e-9), octaheme cyt (6e-6)"]
    end

    subgraph OUT26 ["OUTPUTS (stages/02_capability/)"]
        O26_1["output/step06_foldseek/step06_foldseek_hits_filtered.m8 (72/117) + step06_recovered_annotations.tsv (9 written back)"]
        O26_2["output/step06_foldseek/patched_gff3/ and patched_faa/ (gme:7, sat:1, pae:1)"]
        O26_3["analysis/step06_foldseek_audit.txt (20 COMPLETE; 2 pending GPU PDB)"]
    end

    NEXT26["Proceed to Step 2.7 (27x8 Capability Matrix)"]

    S26_TITLE --> I26_1
    I26_1 --> P26_1
    P26_1 --> P26_2
    P26_2 --> P26_3
    P26_3 --> O26_1
    P26_3 --> O26_2
    P26_3 --> O26_3
    O26_1 --> NEXT26
    O26_3 --> NEXT26
```

---

## Stage 2 — Step 2.7: Strain × Module Capability Matrix (27 × 8)

```mermaid
flowchart TD
    S27_TITLE["STAGE 2 - STEP 2.7: Strain x Module Capability Matrix (27 x 8 PASS)"]

    subgraph IN27 ["INPUTS"]
        I27_1["Stage 0 step05_marker_sets.tsv (35 required markers across 8 modules)"]
        I27_2["Step 2.2 mapper TSVs (50,468 gene->KO pairs across 27 genomes)"]
        I27_3["Step 2.3 confirmed KO dictionary (220 KOs) and Step 2.4 ET screens"]
    end

    subgraph DO27 ["WHAT WAS DONE (code/stage02/stage02_step07_capability_matrix.py)"]
        P27_1["1. Evaluate all 945 (27 x 35) marker rules with explicit AND/OR logic"]
        P27_2["2. Attach real locus tags to every hit (537) and explicit 'absent (...)' to every miss (408)"]
        P27_3["3. Apply Stage 0 Addendum v1.1 (K01604 7.2.4.3 + K00029 1.1.1.40) -> dpr, pth, rfr, sfu ALL 5/5 in M1"]
        P27_4["4. Compute exact unrounded module scores s for all 216 (27 x 8) cells"]
    end

    subgraph OUT27 ["OUTPUTS (stages/02_capability/)"]
        O27_1["output/step07_marker_hits_detail.tsv (945 rows)"]
        O27_2["output/step07_capability_matrix_long.tsv (216 rows)"]
        O27_3["output/step07_capability_matrix.tsv and .md (27 x 8 matrix)"]
        O27_4["analysis/step07_capability_matrix_audit.txt (OVERALL STATUS: PASS)"]
    end

    NEXT27["Proceed to Step 2.8 (Carrier Sets C_m and Stop-check A)"]

    S27_TITLE --> I27_1
    S27_TITLE --> I27_2
    S27_TITLE --> I27_3
    I27_1 --> P27_1
    I27_2 --> P27_1
    I27_3 --> P27_1
    P27_1 --> P27_2
    P27_2 --> P27_3
    P27_3 --> P27_4
    P27_4 --> O27_1
    P27_4 --> O27_2
    P27_4 --> O27_3
    P27_4 --> O27_4
    O27_1 --> NEXT27
    O27_2 --> NEXT27
    O27_4 --> NEXT27
```

---

## Stage 2 — Step 2.8: Carrier Sets (`C_m`) & Stop-check A (STAGE 2 COMPLETE)

```mermaid
flowchart TD
    S28_TITLE["STAGE 2 - STEP 2.8: Carrier Sets C_m and Stop-check A"]

    subgraph IN28 ["INPUTS"]
        I28_1["step07_capability_matrix_long.tsv (216 cells) and step07_marker_hits_detail.tsv"]
        I28_2["step02_ko_summary.tsv (6 diff-strain flags) and config/pipeline_config.json (0.67)"]
    end

    subgraph DO28 ["WHAT WAS DONE (code/stage02/stage02_step08_carrier_sets.py)"]
        P28_1["1. Classify every (module, strain) cell strictly: full (s=1.0), partial (0.67<=s<1.0), absent (s<0.67)"]
        P28_2["2. Run 7 exit-1 rule assertions (no rounding up, locus tags, C_m=full only, M1-M5, M4 12/12 Archaea)"]
        P28_3["3. Resolve all 4 high-priority flags: M1 v1.1 (5 full), M5 physiology table, M6b EET score (0-4), 6 diff-strain audit (195/210)"]
        P28_4["4. Emit Stop-check A verdict and verify all 22/22 Stage 2 deliverables"]
    end

    subgraph OUT28 ["OUTPUTS (stages/02_capability/ and top-level analysis/)"]
        O28_1["output/step08_carrier_sets.tsv (216 rows with flags and locus tags)"]
        O28_2["output/step08_carrier_sets_summary.md (C_m lists and biological caveats)"]
        O28_3["analysis/step08_stop_check_A.txt and top-level analysis/stop_check_A.txt"]
        O28_4["analysis/step08_stage2_completion_audit.txt (22/22 deliverables verified)"]
    end

    NEXT28["Proceed to Stage 3 (Safety/virulence/AMR/QS screens)"]

    S28_TITLE --> I28_1
    S28_TITLE --> I28_2
    I28_1 --> P28_1
    I28_2 --> P28_1
    P28_1 --> P28_2
    P28_2 --> P28_3
    P28_3 --> P28_4
    P28_4 --> O28_1
    P28_4 --> O28_2
    P28_4 --> O28_3
    P28_4 --> O28_4
    O28_1 --> NEXT28
    O28_3 --> NEXT28
```

---

## Completed Steps Summary Table

| Step | Phase | Items |
|---|---|---|
| **0.1** | **Inputs** | `stages/00_modules/raw-data/Enzyme list.txt` (copied from repo `data/PCA_DATA 12.12.25/`); `stages/00_modules/raw-data/heat map 12.12.25.xlsx` (`Sheet1`) |
| **0.1** | **Script** | `code/stage00/stage00_step01_inventory.py` (Python stdlib only; no external packages or web calls) |
| **0.1** | **Outputs** | `step01_enzyme_list_parsed.csv` (49 rows); `step01_workbook_enzymes_parsed.csv` (40 rows); `step01_combined_inventory.csv` (89 rows); `step01_reaction_list.md`; `analysis/step01_source_audit.txt` |
| **0.2** | **Inputs** | `stages/00_modules/output/step01_reaction_list.md`; PDF Stage 0 table (pp. 4–5) & Buswell yields (p. 22) |
| **0.2** | **Script** | `code/stage00/stage00_step02_balance.py` (Python stdlib only; atom, charge, e⁻, and Buswell verification) |
| **0.2** | **Outputs** | `step02_balanced_reactions.tsv` (11 rows, **ALL PASS**); `step02_balanced_reactions.md`; `analysis/step02_balance_audit.txt` |
| **0.3** | **Inputs** | `step01_combined_inventory.csv` (43 ECs + no-EC rows); 3 PDF `†` additions (`6.2.1.1`, `7.2.1.4`, `1.8.98.1`); KEGG REST API + MetaCyc 30.1 (`websvc.biocyc.org`) |
| **0.3** | **Script** | `code/stage00/stage00_step03_ec_ko_check.py` + `code/stage00/stage00_step03_metacyc_check.py` (stdlib only; local raw caches for offline replay) |
| **0.3** | **Outputs** | `raw-data/kegg_cache/` & `metacyc_cache/`; `step03_ec_verification.tsv`; `step03_ec_verification_kegg_metacyc.tsv` (**49/49 agree**); `step03_enzyme_ec_ko_mapping.tsv` (59 rows); `step03_ec_ko_report.md`; `analysis/step03_kegg_audit.txt` & `step03_metacyc_audit.txt` |
| **0.4** | **Inputs** | `step02_balanced_reactions.tsv` (11 entries); `step03_ec_verification_kegg_metacyc.tsv` (49 rows) |
| **0.4** | **Script** | `code/stage00/stage00_step04_lock_modules.py` (Python stdlib only; enforces unique IDs and 100% mapping) |
| **0.4** | **Outputs** | `step04_locked_modules.tsv` (8 rows); `step04_locked_modules.md`; `analysis/step04_module_lock_audit.txt` (**PASS**) |
| **0.5** | **Inputs** | `step03_ec_verification_kegg_metacyc.tsv`; `step04_locked_modules.tsv`; workbook alt rules & PDF Stage 0/2 notes |
| **0.5** | **Script** | `code/stage00/stage00_step05_marker_sets.py` (Python stdlib only; validates unique IDs, EC verification, exclusions) |
| **0.5** | **Outputs** | `step05_marker_sets.tsv` (37 rows); `step05_marker_set_summary.tsv` (8 rows); `step05_marker_sets.md`; `analysis/step05_marker_set_audit.txt` (**PASS**) |
| **0.6** | **Inputs** | PDF p. 1 core rule; `step04_locked_modules.tsv`; `step05_marker_sets.tsv` & summary |
| **0.6** | **Script** | `code/stage00/stage00_step06_membership_rule.py` (Python stdlib only; verifies 9/9 verbatim clauses) |
| **0.6** | **Outputs** | `step06_membership_rule_verbatim.md`; `step06_module_table_with_rule_header.csv` & `.md`; `analysis/step06_rule_audit.txt` (**PASS**) |
| **0.7** | **Inputs** | `step02_balanced_reactions.tsv` (`R07`–`R10`); `step06_module_table_with_rule_header.csv` (`M6a`, `M6b`) |
| **0.7** | **Script** | `code/stage00/stage00_step07_transfer_scenarios.py` (Python stdlib only; full Stage 0 audit) |
| **0.7** | **Outputs** | `step07_transfer_scenarios.tsv` & `.md`; `analysis/step07_stage0_completion_audit.txt` (**STAGE 0 COMPLETE — PASS**) |
| **1.1** | **Inputs** | `stages/01_genomes/raw-data/genome_data/*.fna` (27 FASTAs, 36 contigs); `Micro - organisms with KEGG Code.txt` |
| **1.1** | **Script** | `code/stage01/stage01_step01_inventory.py` (Python stdlib only; exact FASTA stats) |
| **1.1** | **Outputs** | `step01_genome_inventory.tsv` (27 rows); `step01_contig_headers.tsv` (36 rows); `step01_genome_inventory.md`; `analysis/step01_inventory_audit.txt` (**PASS**) |
| **1.2** | **Inputs** | 27 `.fna` files; pinned container `quay.io/biocontainers/quast:5.3.0--py313pl5321h5ca1c30_2` |
| **1.2** | **Script** | `code/stage01/stage01_step02_quast.sh` |
| **1.2** | **Outputs** | `output/step02_quast/transposed_report.tsv`, `report.tsv`, `report.html`, `quast.log`; `analysis/step02_quast_audit.txt` (**0 mismatches, PASS**) |
| **1.3** | **Inputs** | 27 `.fna` files; CheckM2 DB (`databases/checkm2/`, MD5 verified); `checkm2:1.1.0--pyhdfd78af_3` |
| **1.3** | **Script** | `code/stage01/stage01_step03_checkm2.sh` (`--threads 2 --lowmem`) |
| **1.3** | **Outputs** | `output/step03_checkm2/quality_report.tsv`; `step03_qc_merged.tsv` & `.md`; `analysis/step03_checkm2_audit.txt` (**27/27 PASS, 1 borderline `sfu` 4.99%**) |
| **1.4** | **Inputs** | `step03_qc_merged.tsv`; NCBI E-utilities + GTDB REST API |
| **1.4** | **Script** | `code/stage01/stage01_step04_gtdb_api.py` (cached raw JSONs for offline replay) |
| **1.4** | **Outputs** | `raw-data/gtdb_ncbi_cache/`; `step04_taxonomy_gtdb_ncbi.tsv` & `.md`; `analysis/step04_gtdb_api_audit.txt` (**27/27 PASS**) |
| **1.5** | **Inputs** | 21 GTDB self-reps; 5 GTDB rep FASTAs (`mfi`, `mth`, `pae`, `ppu`, `smar`) + `metz` vs `mth`; `fastani:1.34--hb66fcc3_7` |
| **1.5** | **Script** | `code/stage01/stage01_step05_fastani.sh` |
| **1.5** | **Outputs** | `output/step05_fastani/pairs.tsv` & `fastani_results.tsv`; `analysis/step05_fastani_audit.txt` (**26/27 PASS; `metz` <80%**) |
| **1.6** | **Inputs** | `step05_fastani/fastani_results.tsv`; GTDB species designations |
| **1.6** | **Script** | `code/stage01/stage01_step07_reconcile.py` |
| **1.6** | **Outputs** | `output/step06_tygs_candidates.tsv` (`metz`); `analysis/step06_tygs_audit.txt` (**PENDING_TYGS_WEB**) |
| **1.7** | **Inputs** | `step03_qc_merged.tsv`; `step04_taxonomy_gtdb_ncbi.tsv`; `step05_fastani/fastani_results.tsv` |
| **1.7** | **Script** | `code/stage01/stage01_step07_reconcile.py` |
| **1.7** | **Outputs** | `output/step07_master_genome_inventory.tsv` & `.md` (27 rows); `analysis/step07_stage1_completion_audit.txt` (**STAGE 1 COMPLETE — PASS**) |
| **2.1** | **Inputs** | `step04_taxonomy_gtdb_ncbi.tsv` (FTP paths); `step07_master_genome_inventory.tsv`; Stage 1 Prodigal `.faa` |
| **2.1** | **Script** | `code/stage02/stage02_step01_pgap_and_prodigal.py` |
| **2.1** | **Outputs** | `output/step01_annotations/pgap/` (27 `.faa`/`.gff3`/`.gbff`, gitignored); `step01_annotation_summary.tsv` & `.md`; `analysis/step01_annotation_audit.txt` (**27/27 PASS**) |
| **2.2** | **Inputs** | `step07_master_genome_inventory.tsv`; KEGG REST API `/link/ko/<org>`; `databases/kofamscan/ko_list` |
| **2.2** | **Script** | `code/stage02/stage02_step02_kegg_ko_mapper.py` (cached raw KEGG responses) |
| **2.2** | **Outputs** | `output/step02_ko_assignment/*.mapper.tsv` (50,468 pairs); `step02_ko_summary.tsv` & `.md`; `analysis/step02_ko_assignment_audit.txt` (**27/27 mapped; 6 diff-strain flagged**) |
| **2.3** | **Inputs** | Stage 0 `step05_marker_sets.tsv` (201 KOs); PDF Stage 2 extra KOs (19 KOs); KEGG batch `/get/ko` |
| **2.3** | **Script** | `code/stage02/stage02_step03_confirm_kos.py` (cached raw KEGG responses) |
| **2.3** | **Outputs** | `output/step03_confirmed_marker_kos.tsv` (220/220); `step03_marker_ko_list.txt`; `analysis/step03_ko_lookup_audit.txt` (**PASS**) |
| **2.4** | **Inputs** | 27 PGAP `.faa` + GFF3 locus-tag maps; `step07_master_genome_inventory.tsv` |
| **2.4** | **Script** | `code/stage02/stage02_step04_et_screens.py` (stdlib Python motif + annotation screens) |
| **2.4** | **Outputs** | `output/step04_et_screens/` (1,171 total hits, 234 `CxxCH≥3`, 41 PilA candidates); `analysis/step04_et_screens_audit.txt` (**PASS**) |
| **2.5** | **Inputs** | 27 PGAP `.faa`/`.gff3` files (Step 2.1); Step 2.4 ET hits & `CxxCH≥2` hypotheticals |
| **2.5** | **Script** | `code/stage02/stage02_step05_select_hypotheticals.py` + `stage02_alphafold_foldseek_25_26.py` |
| **2.5** | **Outputs** | `step05_colabfold_candidates.tsv` (435); `step05_alphafold_db_results.tsv` (**28/30 AFDB PDBs, 26 `pLDDT≥70`, 2 pending GPU**); `analysis/step05_colabfold_audit.txt` |
| **2.6** | **Inputs** | 26 retrieved `pLDDT≥70` AlphaFold DB PDBs; Foldseek public API (`pdb100` + `afdb_swissprot`) |
| **2.6** | **Script** | `code/stage02/stage02_step06_foldseek_prep.py` + `stage02_alphafold_foldseek_25_26.py` |
| **2.6** | **Outputs** | `step06_foldseek_hits.m8` (117 / **26/26 queries**); `step06_foldseek_hits_filtered.m8` (**72** `e≤1e-3, prob≥0.90`); `step06_recovered_annotations.tsv` + `patched_gff3/` + `patched_faa/` (**9 written back**) |
| **2.7** | **Inputs** | Stage 0 `step05_marker_sets.tsv` + **Addendum `v1.1`** (`K01604`, `K00029`); Step 2.2 mapper TSVs; Step 2.3 KOs (227); Step 2.4 ET + DIAMOND screens |
| **2.7** | **Script** | `code/stage02/stage02_step07_capability_matrix.py` + `stage02_resolve_priority_issues.py` |
| **2.7** | **Outputs** | `step07_marker_hits_detail.tsv` (945 rows: **537 hit / 408 absent**); `step07_supplementary_markers.tsv`; `step02_diff_strain_full_marker_audit.tsv` (195/210 exact agree); `analysis/step07_capability_matrix_audit.txt` (**PASS**) |
| **2.8** | **Inputs** | `step07_capability_matrix_long.tsv`; `step07_marker_hits_detail.tsv`; `step02_ko_summary.tsv`; `config/pipeline_config.json` (`0.67`) |
| **2.8** | **Script** | `code/stage02/stage02_step08_carrier_sets.py` + `stage02_resolve_priority_issues.py` |
| **2.8** | **Outputs** | `step08_carrier_sets.tsv` (216 rows); `step08_m5_physiology_flags.tsv` (6 acetoclasts / 5 hydrog. FPs); `step08_m6b_eet_machinery.tsv` (`gme`/`sat` `4/4`, `gsu` `3/4`); `analysis/stop_check_A.txt` (**4/4 high-priority resolved**) |
| **Next** | **Stage 3** | Safety, virulence, AMR, BGC, mobile-element, and QS screens (all 27 genomes) |
