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

## Stage 3 — Step 3.2: Human-Pathogenicity Virulence Screen (VFDB + DIAMOND `2.2.9`)

```mermaid
flowchart TD
    S32_TITLE["STAGE 3 - STEP 3.2: VFDB Virulence Screen (27/27 PASS — Pool A/B Clean)"]

    subgraph IN32 ["INPUTS"]
        I32_1["Official ABRicate VFDB CDS DB (35,165 translated proteins, SHA-256 verified)"]
        I32_2["27 local PGAP .faa/.gff3 proteomes (Stage 2 Step 2.1)"]
    end

    subgraph DO32 ["WHAT WAS DONE (code/stage03/stage03_step02_vfdb_diamond.py)"]
        P32_1["1. Translate VFDB table 11 -> build DIAMOND DB (gitignored)"]
        P32_2["2. Run diamond 2.2.9 blastp --sensitive across all 27 PGAP proteomes (e<=1e-10)"]
        P32_3["3. Classify strict (>=80/80/80) vs relaxed (>=60/60/60) and verify Pool A/B for toxins/T3SS"]
    end

    subgraph OUT32 ["OUTPUTS (stages/03_screens/)"]
        O32_1["output/step02_vfdb/vfdb_strict_hits_80_80.tsv (662 hits) and _relaxed.tsv (1,246)"]
        O32_2["output/step02_vfdb/vfdb_strain_summary.tsv and .md (27 rows)"]
        O32_3["analysis/step02_vfdb_audit.txt (0 toxins/T3SS in all 21 Pool A/B; pae=408, smar=52 in Pool C)"]
    end

    NEXT32["NOTE: Steps 3.1, 3.3-3.8 remain SKIPPED by user decision. Proceeds to Stage 4."]

    S32_TITLE --> I32_1
    S32_TITLE --> I32_2
    I32_1 --> P32_1
    P32_1 --> P32_2
    I32_2 --> P32_2
    P32_2 --> P32_3
    P32_3 --> O32_1
    P32_3 --> O32_2
    P32_3 --> O32_3
    O32_2 --> NEXT32
    O32_3 --> NEXT32
```

---

## Stage 4 — Step 4.1: Split by Oxygen Requirement

```mermaid
flowchart TD
    S41_TITLE["STAGE 4 - STEP 4.1: Oxygen Requirement Split (27/27 PASS)"]

    subgraph IN41 ["INPUTS"]
        I41_1["physiology_literature_27_strains.tsv (cited O2 class per strain)"]
        I41_2["Stage 1 step07_master_genome_inventory.tsv"]
    end

    subgraph DO41 ["WHAT WAS DONE (code/stage04/stage04_step01_to_04_filter.py)"]
        P41_1["1. Route strict/aerotolerant anaerobes (incl. gsu) to anaerobic candidates"]
        P41_2["2. Keep facultative Fe-reducers (rfr, son) flagged for Stage 7/8 check"]
        P41_3["3. Route aerobic/pathogenic strains (cgt, pae, ppu, smar) to Pool C negative controls"]
    end

    subgraph OUT41 ["OUTPUTS (stages/04_filter/)"]
        O41_1["output/step01_oxygen_split.tsv (27 rows: 23 A/B candidates, 4 Pool C)"]
        O41_2["analysis/step01_oxygen_split_audit.txt (OVERALL STATUS: PASS)"]
    end

    NEXT41["Proceed to Step 4.2 (Temperature split 35 C vs 55 C)"]

    S41_TITLE --> I41_1
    S41_TITLE --> I41_2
    I41_1 --> P41_1
    I41_2 --> P41_1
    P41_1 --> P41_2
    P41_2 --> P41_3
    P41_3 --> O41_1
    P41_3 --> O41_2
    O41_1 --> NEXT41
    O41_2 --> NEXT41
```

---

## Stage 4 — Step 4.2: Split by Temperature (`35 °C / 308 K` vs. `55 °C / 328 K`)

```mermaid
flowchart TD
    S42_TITLE["STAGE 4 - STEP 4.2: Temperature Split (Pool A 35 C vs Pool B 55 C)"]

    subgraph IN42 ["INPUTS"]
        I42_1["step01_oxygen_split.tsv (23 anaerobic candidates + 4 Pool C)"]
        I42_2["config/pipeline_config.json (35 C / 308 K, 55 C / 328 K)"]
    end

    subgraph DO42 ["WHAT WAS DONE (code/stage04/stage04_step01_to_04_filter.py)"]
        P42_1["1. Test Tmin <= Tset <= Tmax; resolve mthr dual-range (30-55 C) by nearest Topt -> Pool B"]
        P42_2["2. Assign Pool A (18 PASS; son upper-edge 35 C, gme/gsu/mbg |dT|>=5 C) and Pool B (4 PASS)"]
        P42_3["3. Exclude rfr strictly on Tmax=30 C < 35 C (keep for optional 30 C sensitivity)"]
    end

    subgraph OUT42 ["OUTPUTS (stages/04_filter/)"]
        O42_1["output/step02_temperature_split.tsv (27 rows, exact |Tset-Topt|)"]
        O42_2["output/step02_pools_after_temp.md (Pool A=18, B=4, C=4, excl=1)"]
        O42_3["analysis/step02_temperature_split_audit.txt (zero A/B overlap, PASS)"]
    end

    NEXT42["Proceed to Step 4.3 (pH 7.0 and salinity overlap)"]

    S42_TITLE --> I42_1
    S42_TITLE --> I42_2
    I42_1 --> P42_1
    I42_2 --> P42_1
    P42_1 --> P42_2
    P42_2 --> P42_3
    P42_3 --> O42_1
    P42_3 --> O42_2
    P42_3 --> O42_3
    O42_1 --> NEXT42
    O42_3 --> NEXT42
```

---

## Stage 4 — Step 4.3: pH (`~7.0`) & Salinity Overlap Check

```mermaid
flowchart TD
    S43_TITLE["STAGE 4 - STEP 4.3: pH 7.0 and Salinity Overlap Check (PASS)"]

    subgraph IN43 ["INPUTS"]
        I43_1["step02_temperature_split.tsv (22 active Pool A/B strains)"]
        I43_2["physiology_literature_27_strains.tsv (pH min-opt-max and NaCl)"]
    end

    subgraph DO43 ["WHAT WAS DONE (code/stage04/stage04_step01_to_04_filter.py)"]
        P43_1["1. Verify pH_min <= 7.0 <= pH_max (22/22 Pool A/B strains PASS)"]
        P43_2["2. Flag pH opt shift >= 0.5 (mba=6.3, mcj=7.6, mfi=7.6)"]
        P43_3["3. Flag NaCl clash (mmp marine 0.5-4%, mac 1.2%, mba 1.0% vs mcj salt-sensitive)"]
    end

    subgraph OUT43 ["OUTPUTS (stages/04_filter/)"]
        O43_1["output/step03_ph_salinity_check.tsv (27 rows)"]
        O43_2["analysis/step03_ph_salinity_audit.txt (0 pH fails, PASS)"]
    end

    NEXT43["Proceed to Step 4.4 (Donor-substrate capability)"]

    S43_TITLE --> I43_1
    S43_TITLE --> I43_2
    I43_1 --> P43_1
    I43_2 --> P43_1
    P43_1 --> P43_2
    P43_2 --> P43_3
    P43_3 --> O43_1
    P43_3 --> O43_2
    O43_1 --> NEXT43
    O43_2 --> NEXT43
```

---

## Stage 4 — Step 4.4: Donor-Substrate Capability Check

```mermaid
flowchart TD
    S44_TITLE["STAGE 4 - STEP 4.4: Donor-Substrate Capability (8x9 Pool A, 1x3 Pool B)"]

    subgraph IN44 ["INPUTS"]
        I44_1["Stage 2 step08_carrier_sets.tsv (Addendum v1.1 C_m), M5 flags, M6b EET scores"]
        I44_2["physiology_literature_27_strains.tsv (propionate, butyrate, ethanol, acetate, H2/formate)"]
    end

    subgraph DO44 ["WHAT WAS DONE (code/stage04/stage04_step01_to_04_filter.py)"]
        P44_1["1. Pair genomic C_m (M1-M5) with cited substrates; enforce M5 catabolic filter (6 true acetoclasts)"]
        P44_2["2. Assign Pool A (8 ox x 9 meth; gsu kept via acetate) and Pool B (pth x 3 meth)"]
        P44_3["3. Log genome-vs-lit catches (sat, son lactate/formate, dsy EA, gsu M1) and Stage 8.4 dG' pending"]
    end

    subgraph OUT44 ["OUTPUTS (stages/04_filter/)"]
        O44_1["output/step04_donor_substrate_capability.tsv (27 rows)"]
        O44_2["output/step04_donor_substrate_summary.md"]
        O44_3["analysis/step04_substrate_capability_audit.txt (OVERALL STATUS: PASS)"]
    end

    NEXT44["Proceed to Step 4.5 (H2 Ks and acetate Km kinetics)"]

    S44_TITLE --> I44_1
    S44_TITLE --> I44_2
    I44_1 --> P44_1
    I44_2 --> P44_1
    P44_1 --> P44_2
    P44_2 --> P44_3
    P44_3 --> O44_1
    P44_3 --> O44_2
    P44_3 --> O44_3
    O44_1 --> NEXT44
    O44_3 --> NEXT44
```

---

## Stage 4 — Step 4.5: Verified H₂, Acetate & Formate Kinetics (`v2` — 109-DOI Workbook)

```mermaid
flowchart TD
    S45_TITLE["STAGE 4 - STEP 4.5: Verified Kinetics (27/27 Strains, 109 DOIs PASS)"]

    subgraph IN45 ["INPUTS"]
        I45_1["raw-data/step45_verified_kinetics_109doi.xlsx (4 sheets, SHA-256 de73e8d6...)"]
        I45_2["Stage 2 M5 physiology flags (step08_m5_physiology_flags.tsv)"]
    end

    subgraph DO45 ["WHAT WAS DONE (stage04_ingest_109doi_and_verify.py + stage04_update_with_109doi.py)"]
        P45_1["1. Parse all 4 sheets (stdlib zipfile/XML) -> 4 clean TSVs incl. 109 unique DOIs (0 missing)"]
        P45_2["2. Verify dual-M5 ratio: mba/mcj Ac Ks = 3.83x (4.60/1.20 mM); Ac thr = 168.57x (1.180/0.007 mM)"]
        P45_3["3. Export 8 BioAug/DIET parameters (1:1:1 ratio, 10% dose, washout D, 2-4 g/L NaCl, -0.7 V warning)"]
    end

    subgraph OUT45 ["OUTPUTS (stages/04_filter/)"]
        O45_1["output/step05_kinetics_h2_acetate.tsv (27 rows, 22 mu_max, exact NR/N/A kept)"]
        O45_2["raw-data/step45_affinity_comparison.tsv + bioaugmentation_diet_params.tsv + verified_sources_109_dois.tsv"]
        O45_3["analysis/step05_kinetics_audit.txt + step45_109doi_verification_report.md (PASS)"]
    end

    NEXT45["Proceed to Step 4.6 (BSL + Step 3.2 VFDB risk flags)"]

    S45_TITLE --> I45_1
    S45_TITLE --> I45_2
    I45_1 --> P45_1
    I45_2 --> P45_1
    P45_1 --> P45_2
    P45_2 --> P45_3
    P45_3 --> O45_1
    P45_3 --> O45_2
    P45_3 --> O45_3
    O45_1 --> NEXT45
    O45_3 --> NEXT45
```

---

## Stage 4 — Step 4.6: Apply Stage 3 Risk & BSL Flags (`v2` — Step 3.2 VFDB + BSL Verified)

```mermaid
flowchart TD
    S46_TITLE["STAGE 4 - STEP 4.6: BSL + VFDB Risk Flags (0 Strict Hits in 18 A+B)"]

    subgraph IN46 ["INPUTS"]
        I46_1["Stage 3 Step 3.2 VFDB summary (stages/03_screens/output/step02_vfdb/vfdb_strain_summary.tsv)"]
        I46_2["109-DOI workbook BSL column (BSL-2 hard veto: pae, smar)"]
    end

    subgraph DO46 ["WHAT WAS DONE (code/stage04/stage04_update_with_109doi.py)"]
        P46_1["1. Integrate BSL-1/BSL-2 with real VFDB strict (80/80) & relaxed (60/60) hit counts"]
        P46_2["2. Verify 0 BSL-2 and 0 strict VFDB hits across all 18 active Pool A+B strains"]
        P46_3["3. Log remaining Stage 3 steps (3.1, 3.3-3.8) transparently as SKIPPED_BY_USER"]
    end

    subgraph OUT46 ["OUTPUTS (stages/04_filter/)"]
        O46_1["output/step06_stage3_flags_status.tsv (27 rows: BSL + VFDB + skip status)"]
        O46_2["analysis/step06_stage3_flags_audit.txt (PASS_WITH_STEP3_2_VFDB_AND_BSL_VERIFIED)"]
    end

    NEXT46["Proceed to Step 4.7 (v2 itertools consortium enumeration)"]

    S46_TITLE --> I46_1
    S46_TITLE --> I46_2
    I46_1 --> P46_1
    I46_2 --> P46_1
    P46_1 --> P46_2
    P46_2 --> P46_3
    P46_3 --> O46_1
    P46_3 --> O46_2
    O46_1 --> NEXT46
    O46_2 --> NEXT46
```

---

## Stage 4 — Step 4.7: Frozen Candidate Consortium List (`v2` — `itertools`)

```mermaid
flowchart TD
    S47_TITLE["STAGE 4 - STEP 4.7: Candidate Consortia v2 (2,652 Pool A + 7 Pool B = 2,659)"]

    subgraph IN47 ["INPUTS"]
        I47_1["109-DOI filtered pools: Pool A (6 ox x 8 meth) and Pool B (1 ox x 3 meth)"]
        I47_2["Stage 2 C_m (Addendum v1.1), catabolic M5 filter, M6b EET scores, config size 2-5"]
    end

    subgraph DO47 ["WHAT WAS DONE (code/stage04/stage04_update_with_109doi.py)"]
        P47_1["1. Apply 109-DOI vetoes: remove ckl (chain elongator), dsy (dechlorinator), mmp (marine); son -> Pool C"]
        P47_2["2. Enumerate size 2-5 (max 3 ox, 3 meth) via itertools; tag strict_keep_only (4x7 = 742)"]
        P47_3["3. Verify 0 mmp+mcj clashes (was 344), Pool B == 7 PASS, raw 10x9 == 12,495 PASS"]
    end

    subgraph OUT47 ["OUTPUTS (stages/04_filter/)"]
        O47_1["output/step07_candidate_consortia.tsv (2,659 frozen rows; v1 snapshot kept in v1_pre_109doi/)"]
        O47_2["output/step07_candidate_consortia_summary.md"]
        O47_3["analysis/step07_consortia_enumeration_audit.txt (PASS v2 VERIFIED)"]
    end

    NEXT47["Proceed to Step 4.8 (Frozen exclusion ledger v2)"]

    S47_TITLE --> I47_1
    S47_TITLE --> I47_2
    I47_1 --> P47_1
    I47_2 --> P47_1
    P47_1 --> P47_2
    P47_2 --> P47_3
    P47_3 --> O47_1
    P47_3 --> O47_2
    P47_3 --> O47_3
    O47_1 --> NEXT47
    O47_3 --> NEXT47
```

---

## Stage 4 — Step 4.8: Frozen Exclusion Ledger (`v2` — STAGE 4 COMPLETE)

```mermaid
flowchart TD
    S48_TITLE["STAGE 4 - STEP 4.8: Exclusion Ledger v2 (14 A + 4 B + 5 C + 4 Excl = 27/27)"]

    subgraph IN48 ["INPUTS"]
        I48_1["Stage 4 Steps 4.1-4.7 outputs + 109-DOI workbook + Step 3.2 VFDB summary"]
    end

    subgraph DO48 ["WHAT WAS DONE (code/stage04/stage04_update_with_109doi.py)"]
        P48_1["1. Assign every strain a verdict with deciding numbers, BSL, VFDB count, and DOIs"]
        P48_2["2. Preserve v1 snapshot (v1_pre_109doi/) and emit step08_v1_vs_v2_diff.md"]
        P48_3["3. Verify all 21/21 Stage 4 v2 deliverables exist (18 active GEMs for Stage 5)"]
    end

    subgraph OUT48 ["OUTPUTS (stages/04_filter/)"]
        O48_1["output/step08_final_pools_A_B_C.tsv (27 rows)"]
        O48_2["output/step08_exclusion_ledger.tsv, .md, and step08_v1_vs_v2_diff.md"]
        O48_3["analysis/step08_stage4_completion_audit.txt (STAGE 4 v2 COMPLETE — PASS)"]
    end

    NEXT48["Proceed to Stage 5 (Retrieve/build 18 active Pool A/B GEMs)"]

    S48_TITLE --> I48_1
    I48_1 --> P48_1
    P48_1 --> P48_2
    P48_2 --> P48_3
    P48_3 --> O48_1
    P48_3 --> O48_2
    P48_3 --> O48_3
    O48_2 --> NEXT48
    O48_3 --> NEXT48
```

---

## Stage 5 — Steps 5.1–5.3: Published GEMs + `CarveMe` vs. `gapseq 2.1.0` Selection

```mermaid
flowchart TD
    S51_TITLE["STAGE 5 - STEPS 5.1-5.3: 18/18 Active Pool A+B GEMs (SBML L3 FBC v2)"]

    subgraph IN51 ["INPUTS"]
        I51_1["Stage 4 v2 active pools (14 Pool A + 4 Pool B = 18 strains: 7 Bact, 11 Arch)"]
        I51_2["PGAP .faa proteomes (Step 2.1) + Published SBMLs (BiGG, BioModels, microbialSim)"]
        I51_3["gapseq Zenodo 20446806 DBs (55M Archaea + 1.0G Bacteria, MD5 verified)"]
    end

    subgraph DO51 ["WHAT WAS DONE (code/stage05/)"]
        P51_1["5.1 Retrieve & standardize 7 published GEMs (gme, gsu*, sfu, mac, mba*, mhu, mth); reject iJS747 & iVS941"]
        P51_2["5.2 Bacteria (4 + gsu bench): run CarveMe 1.6.6 (gramneg/grampos, SCIP) AND gapseq 2.1.0 (diamond, -b neg/pos)"]
        P51_3["5.3 Archaea (7): run CarveMe 1.6.6 (archaea) AND gapseq 2.1.0 (diamond, -b archaea) — gapseq wins 7/7 (+28-40 pts)"]
        P51_4["Score all 12 pairs on balance, GPR%, growth, ATP loop, MCR/MTR/Hdr/cofactors & donor exchanges -> pick 18/18"]
    end

    subgraph OUT51 ["OUTPUTS (stages/05_gems/)"]
        O51_1["output/step01_published/ (7 SBML L3 FBC v2 + inventory/summary + audit)"]
        O51_2["output/step02_carveme/ (12 SBMLs) and output/step03_gapseq/ (12 SBMLs + drafts + media)"]
        O51_3["output/step03_selected/ (18 final GEMs + SHA256SUMS + comparison TSV/MD + manifest TSV/MD)"]
        O51_4["analysis/step01_published_gems_audit.txt + step02_03_carveme_vs_gapseq_audit.txt"]
    end

    NEXT51["Proceed to Step 5.4 (Methanogenesis M4/M5 curation)"]

    S51_TITLE --> I51_1
    S51_TITLE --> I51_2
    S51_TITLE --> I51_3
    I51_1 --> P51_1
    I51_2 --> P51_1
    I51_2 --> P51_2
    I51_3 --> P51_2
    I51_3 --> P51_3
    P51_1 --> P51_4
    P51_2 --> P51_4
    P51_3 --> P51_4
    P51_4 --> O51_1
    P51_4 --> O51_2
    P51_4 --> O51_3
    P51_4 --> O51_4
    O51_3 --> NEXT51
    O51_4 --> NEXT51
```

---

## Stage 5 — Step 5.4: Methanogenesis (`M4`/`M5`) Curation & Functional `CH4` Test

```mermaid
flowchart TD
    S54_TITLE["STAGE 5 - STEP 5.4: Methanogenesis Curation (11/11 Archaea PASS)"]

    subgraph IN54 ["INPUTS"]
        I54_1["output/step03_selected/ (11 archaeal GEMs: 4 Published + 7 gapseq 2.1.0)"]
        I54_2["Stage 0 M4/M5 rules + Stage 4.5 109-DOI guild calls"]
    end

    subgraph DO54 ["WHAT WAS DONE (code/stage05/stage05_step04_methanogenesis_curation.py)"]
        P54_1["1. Audit Wolfe M4 (7/7), M5 (5/5), balanced MCR, HDR, and 5 cofactors (CoM, CoB, F420, H4MPT, MFR)"]
        P54_2["2. Run independent M4 (H2/CO2) and M5 (acetate) FBA CH4 + biomass tests (orig_obj saved before switch)"]
        P54_3["3. Copy curated 18/18 models to step04_curated/ and flag guild mismatches honestly (0 silent tweaks)"]
    end

    subgraph OUT54 ["OUTPUTS (stages/05_gems/)"]
        O54_1["output/step04_curated/ (18 SBMLs + step04_methanogenesis_curation.tsv and .md)"]
        O54_2["analysis/step04_methanogenesis_audit.txt (11/11 MCR+HDR, 10/11 5/5 cof, 5 clean / 6 flagged)"]
    end

    NEXT54["Proceed to Step 5.5 (Second reconstruction status)"]

    S54_TITLE --> I54_1
    S54_TITLE --> I54_2
    I54_1 --> P54_1
    I54_2 --> P54_1
    P54_1 --> P54_2
    P54_2 --> P54_3
    P54_3 --> O54_1
    P54_3 --> O54_2
    O54_1 --> NEXT54
    O54_2 --> NEXT54
```

---

## Stage 5 — Step 5.5: Second Reconstruction Status (`12/18` Dual-Built Early)

```mermaid
flowchart TD
    S55_TITLE["STAGE 5 - STEP 5.5: Second Reconstruction Log (12/18 Dual-Built)"]

    subgraph IN55 ["INPUTS"]
        I55_1["output/step02_carveme/ (12 SBMLs) and output/step03_gapseq/ (12 SBMLs)"]
        I55_2["output/step03_selected/stage5_18_models_manifest.tsv"]
    end

    subgraph DO55 ["WHAT WAS DONE (code/stage05/stage05_step05_06_diff_and_curate.py)"]
        P55_1["1. Confirm all 11 non-published strains + gsu already have BOTH CarveMe 1.6.6 and gapseq 2.1.0"]
        P55_2["2. Log 6 published-primary strains (gme, sfu, mac, mba, mhu, mth) as optional if Stage 9 shortlisted"]
    end

    subgraph OUT55 ["OUTPUTS (stages/05_gems/)"]
        O55_1["output/step05_06_diff/step05_second_reconstruction_log.tsv and .md"]
        O55_2["analysis/step05_second_reconstruction_audit.txt (OVERALL STATUS: PASS)"]
    end

    NEXT55["Proceed to Step 5.6 (Cross-namespace diff and exchange ID map)"]

    S55_TITLE --> I55_1
    S55_TITLE --> I55_2
    I55_1 --> P55_1
    I55_2 --> P55_2
    P55_1 --> O55_1
    P55_2 --> O55_1
    P55_1 --> O55_2
    O55_1 --> NEXT55
    O55_2 --> NEXT55
```

---

## Stage 5 — Step 5.6: Cross-Namespace Diff & 18-Model Exchange ID Map

```mermaid
flowchart TD
    S56_TITLE["STAGE 5 - STEP 5.6: Cross-Namespace Diff and Exchange Map (18/18)"]

    subgraph IN56 ["INPUTS"]
        I56_1["12 paired CarveMe (BiGG) vs gapseq (ModelSEED) SBMLs"]
        I56_2["18 selected GEMs in output/step03_selected/"]
    end

    subgraph DO56 ["WHAT WAS DONE (code/stage05/stage05_step05_06_diff_and_curate.py)"]
        P56_1["1. Map 12/12 pairs by 4-digit EC, reaction name, locus tag, and 15 community exchanges (Jaccard)"]
        P56_2["2. Deep-dive near-ties gsu (95.6 vs 95.0) and sat (92.9 vs 92.6) and write Stage 6 curation to-do"]
        P56_3["3. Build verified 18x15 Exchange ID Map (10 ModelSEED, 7 BiGG, 1 KEGG sfu)"]
    end

    subgraph OUT56 ["OUTPUTS (stages/05_gems/)"]
        O56_1["output/step05_06_diff/step06_carveme_vs_gapseq_diff.tsv and step06_diff_and_curation_todo.md"]
        O56_2["output/step05_06_diff/step06_exchange_id_map_18_models.tsv and .md"]
        O56_3["analysis/step06_diff_audit.txt (OVERALL STATUS: PASS)"]
    end

    NEXT56["Proceed to Step 5.7 (DIET electron bookkeeping)"]

    S56_TITLE --> I56_1
    S56_TITLE --> I56_2
    I56_1 --> P56_1
    P56_1 --> P56_2
    I56_2 --> P56_3
    P56_2 --> O56_1
    P56_3 --> O56_2
    P56_2 --> O56_3
    P56_3 --> O56_3
    O56_2 --> NEXT56
    O56_3 --> NEXT56
```

---

## Stage 5 — Step 5.7: Extracellular Electron-Transfer (`DIET`) Bookkeeping

```mermaid
flowchart TD
    S57_TITLE["STAGE 5 - STEP 5.7: DIET e- Pseudo-Metabolite (0 New ATP Loops)"]

    subgraph IN57 ["INPUTS"]
        I57_1["output/step04_curated/ (18 SBMLs)"]
        I57_2["Stage 2.8 M6b scores (5 DIET donors) + Stage 4.5 DIET evidence (6 acceptors)"]
    end

    subgraph DO57 ["WHAT WAS DONE (code/stage05/stage05_step07_08_eet_and_save.py)"]
        P57_1["1. Add e_diet_e / e_diet_e0 (charge -1, formula empty) to 5 donors (gme, sat, dpr, gsu, sfu) and 6 acceptors (mac, mba, mma, mcj, mvc, mthr)"]
        P57_2["2. Wire electroneutral NADH <-> NAD+ + H+ + 2 e_diet; keep EX_e_diet = (0,0) OFF by default; leave 7 MIET-only untouched"]
        P57_3["3. Verify 11/11 atom-balanced, 9/11 stored dQ=0 (flag mac/mba all-zero legacy charges), and ATPM loop before/OFF/OPEN (0 new loops)"]
    end

    subgraph OUT57 ["OUTPUTS (stages/05_gems/)"]
        O57_1["output/step07_eet/step07_diet_e_bookkeeping.tsv and .md"]
        O57_2["analysis/step07_eet_bookkeeping_audit.txt (OVERALL STATUS: PASS)"]
    end

    NEXT57["Proceed to Step 5.8 (Final SBML L3V1 FBCv2 save and audit)"]

    S57_TITLE --> I57_1
    S57_TITLE --> I57_2
    I57_1 --> P57_1
    I57_2 --> P57_1
    P57_1 --> P57_2
    P57_2 --> P57_3
    P57_3 --> O57_1
    P57_3 --> O57_2
    O57_1 --> NEXT57
    O57_2 --> NEXT57
```

---

## Stage 5 — Step 5.8: Final `18/18` SBML L3V1 FBCv2 Export & Audit (STAGE 5 COMPLETE)

```mermaid
flowchart TD
    S58_TITLE["STAGE 5 - STEP 5.8: Final 18/18 SBML L3V1 FBCv2 (STAGE 5 COMPLETE)"]

    subgraph IN58 ["INPUTS"]
        I58_1["18 in-memory curated + DIET-wired COBRApy models (Steps 5.4 and 5.7)"]
    end

    subgraph DO58 ["WHAT WAS DONE (code/stage05/stage05_step07_08_eet_and_save.py)"]
        P58_1["1. Export 18/18 XMLs as SBML Level 3 Version 1 FBC v2 and verify header via libsbml"]
        P58_2["2. Round-trip reload via cobra.io.read_sbml_model (exact Rxn/Met/Gene match on 18/18)"]
        P58_3["3. Verify non-zero biomass on 18/18 (mhu tested on defined H2/CO2 medium: mu=13.36 h-1) + SHA-256 checksums"]
    end

    subgraph OUT58 ["OUTPUTS (stages/05_gems/)"]
        O58_1["output/step08_final_models/ (18 *.xml + SHA256SUMS.txt + step08_final_models_manifest.tsv and .md)"]
        O58_2["analysis/step08_stage5_completion_audit.txt (STAGE 5 COMPLETE - PASS)"]
    end

    NEXT58["Proceed to Step 5.9 (Full Stage 5 remediation -> 18/18 clean GEMs)"]

    S58_TITLE --> I58_1
    I58_1 --> P58_1
    P58_1 --> P58_2
    P58_2 --> P58_3
    P58_3 --> O58_1
    P58_3 --> O58_2
    O58_1 --> NEXT58
    O58_2 --> NEXT58
```

---

## Stage 5 — Step 5.9: Full Stage 5 Remediation (`18/18` Loop-Free, Anaerobic, Error-Free)

```mermaid
flowchart TD
    S59_TITLE["STAGE 5 - STEP 5.9: Remediation of All 6 Issues (18/18 PASS)"]

    subgraph IN59 ["INPUTS"]
        I59_1["output/step08_final_models/ (v1 snapshot preserved untouched)"]
        I59_2["output/step03_gapseq/ (gsu, sat + new mhu, sfu builds via run_gapseq_mhu_sfu.sh)"]
        I59_3["BiGG universe + gme + mth + API cache (mac/mba charge restore)"]
    end

    subgraph DO59 ["WHAT WAS DONE (code/stage05/stage05_step09_remediate_all.py)"]
        P59_1["P1 & P2: Replace mhu/sfu (ATP loops=1000, SBML err=1/2) & gsu/sat (Cbal 81%) with gapseq 2.1.0 (100% bal, 0 loops, 0 err)"]
        P59_2["P3: Restore mac (495 nz, Cbal 93.0%) & mba (494 nz, Cbal 92.8%) charges (EXACT+dH+stoich); detect mac H4SPT (11/11 5/5 cof)"]
        P59_3["P4: Shut O2=(0,0) on 18/18; flip CODH/ACS anabolic (mbg/mfi/mhu) + add 3 Wolfe steps (mbg/mhu); enable mac CODHr; shut mth stray uptakes; mthr H2=0; anaerobic HemN/HemG/ThiH/5dA salvage (sat/sfu)"]
        P59_4["P5 & P6: Remove dead-end CH4 on Bacteria; cap bounds (mu=0.02-0.22 h-1); export L3V1 FBCv2 (14 ModelSEED + 4 BiGG, 0 KEGG) + libsbml check + SHA256"]
    end

    subgraph OUT59 ["OUTPUTS (stages/05_gems/)"]
        O59_1["output/step09_remediated/ (18 *.xml + SHA256SUMS.txt + summary MD + swap benchmark + charge/guild/EX maps)"]
        O59_2["analysis/step09_remediation_audit.txt (OVERALL STATUS: PASS)"]
    end

    NEXT59["Proceed to Stage 6 GATE 1 (MEMOTE before/after reports + residual mac/mba charge/mass review)"]

    S59_TITLE --> I59_1
    S59_TITLE --> I59_2
    S59_TITLE --> I59_3
    I59_1 --> P59_2
    I59_2 --> P59_1
    I59_3 --> P59_2
    P59_1 --> P59_3
    P59_2 --> P59_3
    P59_3 --> P59_4
    P59_4 --> O59_1
    P59_4 --> O59_2
    O59_1 --> NEXT59
    O59_2 --> NEXT59
```

---

## Stage 6 (GATE 1) — Step 6.1: Baseline `MEMOTE 0.17.0` Snapshots (`18/18` PASS)

```mermaid
flowchart TD
    S61_TITLE["STAGE 6 - STEP 6.1: Baseline MEMOTE 0.17.0 Snapshots (18/18 PASS)"]

    subgraph IN61 ["INPUTS"]
        I61_1["stages/06_qc/input/models/ (18 symlinks to step09_remediated/)"]
        I61_2["Isolated memote_env (python 3.10.22, memote 0.17.0, cobra 0.32.1, glpk)"]
    end

    subgraph DO61 ["WHAT WAS DONE (code/stage06/stage06_step01_memote_before.py)"]
        P61_1["Run official memote report snapshot (full suite, 5 parallel workers, zero skipped tests)"]
        P61_2["Parse embedded JSON from all 18 standalone HTMLs (scores, balance, stoich, EGC dict)"]
        P61_3["Flag MEMOTE-CBS EGC bug: gapseq/gme/mth (-1000,0) reactions flipped to (0,1)"]
    end

    subgraph OUT61 ["OUTPUTS (stages/06_qc/)"]
        O61_1["output/step01_memote_before/ (18 HTMLs 3.7-4.1 MB + summary TSV/MD + 388 flagged issues)"]
        O61_2["15/18 score 88.43-89.53%; mth 84.98%; mac 41.09% & mba 41.76% (legacy annot deficit; 96-98% Cons)"]
        O61_3["analysis/step01_memote_before_audit.txt (18/18 HTML, 18/18 JSON parsed, 18/18 stoich passed)"]
    end

    NEXT61["Proceed to Step 6.2 (Mass & charge imbalance repair)"]

    S61_TITLE --> I61_1
    S61_TITLE --> I61_2
    I61_1 --> P61_1
    I61_2 --> P61_1
    P61_1 --> P61_2
    P61_2 --> P61_3
    P61_3 --> O61_1
    P61_3 --> O61_2
    P61_3 --> O61_3
    O61_1 --> NEXT61
    O61_2 --> NEXT61
    O61_3 --> NEXT61
```

---

## Stage 6 (GATE 1) — Step 6.2: Mass & Charge Repair (`18/18` = `100.00%` Metabolic)

```mermaid
flowchart TD
    S62_TITLE["STAGE 6 - STEP 6.2: Mass & Charge Repair (18/18 = 100.00% Metabolic)"]

    subgraph IN62 ["INPUTS"]
        I62_1["stages/06_qc/input/models/ (18 step09_remediated/ SBMLs, untouched)"]
        I62_2["mba iMG746 formula reference + BiGG universe + Step 6.1 flagged issues"]
    end

    subgraph DO62 ["WHAT WAS DONE (code/stage06/stage06_step02_mass_charge_repair.py)"]
        P62_1["mma/mthr/mvc: cpd27485=R, cpd27448=CH2R (fixes rxn24606/24607 -> 100%)"]
        P62_2["gme: SELCYSS sertrna_sec=C3H6NO2R/+1; GLA udpgalur=C15H19N2O18P2/-3 + catalytic NAD+ fix"]
        P62_3["mac: copy 68 missing formulas (65 mba + 3 own _c) + METSOXR2 met_L_c + citrac_c C5H4O4"]
        P62_4["mac & mba: anchor fdox/fdred (0/-1), Co/2Fe2S/F430/PL/tRNA + exact integer propagation (147 edits)"]
    end

    subgraph OUT62 ["OUTPUTS (stages/06_qc/)"]
        O62_1["output/step02_repaired/ (18 *.xml + SHA256SUMS.txt 18/18 OK + repair_log 147 edits + 0 residuals)"]
        O62_2["18/18 100.00% Mbal & Cbal (metabolic), 0 libsbml err, 11/11 DIET dQ=+0.0, 18/18 mu>0"]
        O62_3["analysis/step02_mass_charge_repair_audit.txt (PASS_100PCT_METABOLIC)"]
    end

    NEXT62["Proceed to Step 6.3 (Canonicalization & expanded 15-sink EGC audit)"]

    S62_TITLE --> I62_1
    S62_TITLE --> I62_2
    I62_1 --> P62_1
    I62_1 --> P62_2
    I62_2 --> P62_3
    P62_1 --> P62_4
    P62_2 --> P62_4
    P62_3 --> P62_4
    P62_4 --> O62_1
    P62_4 --> O62_2
    P62_4 --> O62_3
    O62_1 --> NEXT62
    O62_2 --> NEXT62
    O62_3 --> NEXT62
```

---

## Stage 6 (GATE 1) — Step 6.3: Canonicalization & Expanded `15`-Sink EGC Audit (`0` Hits)

```mermaid
flowchart TD
    S63_TITLE["STAGE 6 - STEP 6.3: Canonicalization & 15-Sink EGC Audit (0 Hits)"]

    subgraph IN63 ["INPUTS"]
        I63_1["output/step02_repaired/ (18 SBML L3V1 FBCv2, 100% Mbal/Cbal)"]
    end

    subgraph DO63 ["WHAT WAS DONE (code/stage06/stage06_step03_energy_cycles.py)"]
        P63_1["Canonicalize 1,133 backward-irrev (-X,0) rxns -> flipped (0,+X) (|dmu| <= 4.82e-10)"]
        P63_2["Verify MEMOTE-CBS 6-sink EGC test pre vs post canonicalization (46 -> 0 hits)"]
        P63_3["Close all uptakes & test 15 sinks (BIO, ATPM, 5 NTP, AcCoA, PMF, Na+, 5 Fritzemeier redox)"]
        P63_4["Test Mode A (OFF, 18), Mode B (DIET-OPEN, 11), Mode C (BIDIR stress, 11)"]
    end

    subgraph OUT63 ["OUTPUTS (stages/06_qc/)"]
        O63_1["output/step03_cycles/ (18 *.xml + SHA256SUMS.txt 18/18 OK + canon log + EGC matrix TSV/MD)"]
        O63_2["29 Mode A+B & 11 Mode C runs: 0 EGC hits; 6/6 acceptors NADH_ox=500.00 only when DIET OPEN"]
        O63_3["analysis/step03_energy_cycles_audit.txt (PASS_ZERO_EGC_AB_AND_CBS)"]
    end

    NEXT63["Proceed to Steps 6.4-6.6 (Growth phenotypes, CH4 test, MEMOTE re-score & GATE 1)"]

    S63_TITLE --> I63_1
    I63_1 --> P63_1
    P63_1 --> P63_2
    P63_2 --> P63_3
    P63_3 --> P63_4
    P63_4 --> O63_1
    P63_4 --> O63_2
    P63_4 --> O63_3
    O63_1 --> NEXT63
    O63_2 --> NEXT63
    O63_3 --> NEXT63
```

---

## Stage 6 (GATE 1) — Step 6.4: Growth Phenotypes & Mandatory Syntroph No-Sink Tests (`100` PASS / `7` NOTE / `2` GAP)

```mermaid
flowchart TD
    S64_TITLE["STAGE 6 - STEP 6.4: Growth Phenotypes & Syntroph No-Sink (100 PASS / 7 NOTE / 2 GAP)"]

    subgraph IN64 ["INPUTS"]
        I64_1["output/step03_cycles/ (18 EGC-free L3V1 FBCv2 GEMs)"]
        I64_2["Stage 4 verified phenotypes & 109 DOIs (step04/step05 TSVs)"]
    end

    subgraph DO64 ["WHAT WAS DONE (code/stage06/stage06_step04_05_curate_and_verify.py)"]
        P64_1["Curate 27 edits: rxn05740 glycogen (mbg/mfi/mhu), rxn90001 rev (swo/sat), close glc/methyl-sulfide/MTTL leaks"]
        P64_2["Close mth FORt (no fdhC) & block ethanol import on 8 gapseq Archaea (prevents 15 CH4 bypass)"]
        P64_3["Test 109 conditions (O2=0, trace AA/SO4=-0.001 on neg/no-sink, GSU_FUM_SOLO control)"]
    end

    subgraph OUT64 ["OUTPUTS (stages/06_qc/)"]
        O64_1["output/step04_phenotypes/step04_phenotype_tests_all_18.{tsv,md}"]
        O64_2["Obligate syntroph no-sink: pth=0.00001, sat=0.00002, sfu=0.00003, swo=0.00000"]
        O64_3["2 honest gaps: GME_ETOH_DIET (ATPM_lb=0.81 + NADH-only) & GSU_ETOH_FUM (gapseq); audit txt"]
    end

    NEXT64["Proceed to Step 6.5 (Methanogenesis CH4 yield & guild exclusivity)"]

    S64_TITLE --> I64_1
    S64_TITLE --> I64_2
    I64_1 --> P64_1
    I64_2 --> P64_3
    P64_1 --> P64_2
    P64_2 --> P64_3
    P64_3 --> O64_1
    P64_3 --> O64_2
    P64_3 --> O64_3
    O64_1 --> NEXT64
    O64_2 --> NEXT64
    O64_3 --> NEXT64
```

---

## Stage 6 (GATE 1) — Step 6.5: Methanogenesis `CH₄` Yield & Guild Exclusivity (`11/11` PASS)

```mermaid
flowchart TD
    S65_TITLE["STAGE 6 - STEP 6.5: Methanogenesis CH4 Yield & Guilds (11/11 PASS)"]

    subgraph IN65 ["INPUTS"]
        I65_1["output/step06_final_models/ (11 Archaea; mba & mcj DIET re-wired to Fd_ox/Fd_red, dQ=0)"]
        I65_2["Baseline uptake bounds (H2=-40, CO2=-25, Ac=-20, For=-40, e_diet=-80; Stage 7.1 refines)"]
    end

    subgraph DO65 ["WHAT WAS DONE (code/stage06/stage06_step04_05_curate_and_verify.py)"]
        P65_1["Test BLANK, M4 (H2/CO2), M5 (Ac), Formate (fdhCAB), DIET e- (6 acceptors), 3 neg ctrls"]
        P65_2["Cross-check mfi negative controls with HiGHS solver (optimal mu=0.00003, CH4=0.00250)"]
        P65_3["Re-verify 18/18 100.00% Mbal/Cbal, 0 libsbml err, 0 MEMOTE-CBS & 0 EGC (Mode A/B/C)"]
    end

    subgraph OUT65 ["OUTPUTS (stages/06_qc/)"]
        O65_1["output/step05_methanogenesis/step05_ch4_yield_and_guild_11.{tsv,md}"]
        O65_2["Exact yields: M4=0.246-0.250, M5=1.000-1.006, DIET=0.125-0.127 (incl. mba/mcj=10.00!)"]
        O65_3["analysis/step05_methanogenesis_audit.txt (PASS — 11/11 Archaea, 8/8 ethanol leaks eliminated)"]
    end

    NEXT65["Proceed to Step 6.6 (Post-repair MEMOTE re-score & GATE 1 / Stop-check B)"]

    S65_TITLE --> I65_1
    S65_TITLE --> I65_2
    I65_1 --> P65_1
    I65_2 --> P65_1
    P65_1 --> P65_2
    P65_2 --> P65_3
    P65_3 --> O65_1
    P65_3 --> O65_2
    P65_3 --> O65_3
    O65_1 --> NEXT65
    O65_2 --> NEXT65
    O65_3 --> NEXT65
```

---

## Stage 6 (GATE 1) — Step 6.6: Post-Repair `MEMOTE 0.17.0` Re-Score & Stop-Check B (`GATE 1`)

```mermaid
flowchart TD
    S66_TITLE["STAGE 6 - STEP 6.6: MEMOTE Re-Score & Stop-Check B (GATE 1 PASS w/ Notes)"]

    subgraph IN66 ["INPUTS"]
        I66_1["output/step06_final_models/ (18 *.xml + SHA256SUMS.txt 18/18 OK + 27-edit log)"]
        I66_2["output/step01_memote_before/ (18 baseline HTMLs + summary TSV)"]
    end

    subgraph DO66 ["WHAT WAS DONE (code/stage06/stage06_step06_memote_after_and_gate1.py)"]
        P66_1["Run official memote report snapshot (full suite, 5 workers) on all 18 Gate-1 models"]
        P66_2["Build side-by-side before vs after diff (scores, consistency, stoich, Mbal/Cbal, EGC)"]
        P66_3["Evaluate Stop-check B / Gate 1 criteria across Steps 6.1-6.6"]
    end

    subgraph OUT66 ["OUTPUTS"]
        O66_1["stages/06_qc/output/step06_memote_after/ (18 HTMLs + before_vs_after TSV/MD)"]
        O66_2["MEMOTE EGC failures 54 -> 9; mac Cons 96.1->98.8%; mba Cbad 53->0; gme Cbad 2->0"]
        O66_3["stages/06_qc/analysis/step06_memote_after_audit.txt + analysis/stop_check_B.txt"]
    end

    NEXT66["Proceed to Stage 7 (Baseline pFBA, FVA, auxotrophy scan, obligate-syntrophy flags)"]

    S66_TITLE --> I66_1
    S66_TITLE --> I66_2
    I66_1 --> P66_1
    I66_2 --> P66_2
    P66_1 --> P66_2
    P66_2 --> P66_3
    P66_3 --> O66_1
    P66_3 --> O66_2
    P66_3 --> O66_3
    O66_1 --> NEXT66
    O66_2 --> NEXT66
    O66_3 --> NEXT66
```

---

## Stage 6 (GATE 1) — Step 6.6b: Final Polish (`18/18` `84.98–89.51%`, Mean `88.56%`, `0` Real EGCs)

```mermaid
flowchart TD
    S66B_TITLE["STAGE 6 - STEP 6.6b: Final Polish (18/18 Mean MEMOTE 88.56%, 0 Real EGCs)"]

    subgraph IN66B ["INPUTS"]
        I66B_1["output/step06_final_models/ (untouched snapshot)"]
        I66B_2["Exact local BiGG annotations (12,742 mets, 25,643 rxns) + Stage 7.1 swo bound (-0.708)"]
    end

    subgraph DO66B ["WHAT WAS DONE (stage06_step06b_polish_all_notes.py + memote_final.py)"]
        P66B_1["gme: Omc cyt c DIET_e_export (GME_ETOH_DIET 0 -> 0.133 h-1, GME_AC_DIET 0.054 h-1)"]
        P66B_2["gsu: block EtOH import (0.558 -> 0.442 = FUM_SOLO); mcj/mma/mthr/mvc: FOR export-only (0.000 CH4)"]
        P66B_3["mthr: delete rxn06696_c0; swo: default butyrate=-0.708 (no glc, no-sink=0); mac/mba: BiGG MIRIAM+SBO"]
        P66B_4["Re-score 9 modified models in MEMOTE 0.17.0 (+9 identical reused); verify gsu/mthr MNXM3=0.0e+00 standalone"]
    end

    subgraph OUT66B ["OUTPUTS (stages/06_qc/)"]
        O66B_1["output/step06b_polished/ (18 *.xml, SHA256SUMS 18/18 OK, symlinked into Stage 7)"]
        O66B_2["output/step06b_memote_final/ (mac 41.1->86.6%, mba 41.8->86.7%, swo 84.4->89.0%, mean 88.56%)"]
        O66B_3["analysis/stop_check_B.txt (18/18 stoich passed, 0 real EGCs, 11/11 CH4 PASS, CLEARED FOR STAGE 7)"]
    end

    NEXT66B["Proceed to Stage 7 (50-DOI workbook archived in stages/07_baseline/raw-data/)"]

    S66B_TITLE --> I66B_1
    S66B_TITLE --> I66B_2
    I66B_1 --> P66B_1
    I66B_1 --> P66B_2
    I66B_2 --> P66B_3
    P66B_1 --> P66B_4
    P66B_2 --> P66B_4
    P66B_3 --> P66B_4
    P66B_4 --> O66B_1
    P66B_4 --> O66B_2
    P66B_4 --> O66B_3
    O66B_1 --> NEXT66B
    O66B_2 --> NEXT66B
    O66B_3 --> NEXT66B
```

---

## Stage 7 — Steps `7.1–7.5`: Solo Baseline, `pFBA`, `FVA`, Auxotrophy Scan & Obligate Syntrophy (`18/18` PASS)

```mermaid
flowchart TD
    S7_TITLE["STAGE 7 - STEPS 7.1-7.5: Solo Baseline & Auxotrophy (18/18 PASS)"]

    subgraph IN7 ["INPUTS"]
        I7_1["stages/07_baseline/input/models/ (18 symlinks to step06b_polished/)"]
        I7_2["raw-data/stage07_medium_bounds_auxotrophy_50doi.xlsx (50 DOIs, SHA-256 cd9be0bb...)"]
    end

    subgraph DO7 ["WHAT WAS DONE (code/stage07/stage07_steps_01_02_03.py + 04_05.py)"]
        P7_1["7.1: Apply Wolin/Balch basal anoxic medium (O2=0, SO4=0 except dpr) + exact WB uptake/GAM/NGAM bounds"]
        P7_2["7.2: Run pFBA (frac=1.0, GLPK warm-start) across all 18 strains (mu=0.014-0.106 h-1)"]
        P7_3["7.3: Run full-genome FVA (0.95) + key-exchange sensitivity (0.90, 231 rows; +/-999999 clamped)"]
        P7_4["7.4: Run 18x31=558 single-metabolite dropouts (20 L-AAs + 11 vitamins/cofactors, ratio<0.05)"]
        P7_5["7.5: Benchmark 7 active donors w/ EA/H2/DIET vs NO sink (+ mono-ferm & excluded ckl ref)"]
    end

    subgraph OUT7 ["OUTPUTS (stages/07_baseline/)"]
        O7_1["output/step01_medium/ (18 *.xml, SHA256SUMS 18/18 OK, WB-vs-SBML audit) + step02_pfba/ (18 TSVs)"]
        O7_2["output/step03_fva/ (18 full TSVs + 231 key-EX rows; pyTFA/eQuilibrator queued for Stage 8.4)"]
        O7_3["output/step04_auxotrophy/ (558 rows, 28 AUX calls: B2, Met, His, Lys, Pro, Tyr, Thr, Ser, pABA)"]
        O7_4["output/step05_syntrophy/ (7/7 donors strictly sink-dependent; NO_SINK mu=0.00000-0.00005)"]
    end

    NEXT7["Proceed to Stage 8 (Pairs + dG': SMETANA, MIET vs DIET coupling, eQuilibrator 3.0)"]

    S7_TITLE --> I7_1
    S7_TITLE --> I7_2
    I7_1 --> P7_1
    I7_2 --> P7_1
    P7_1 --> P7_2
    P7_2 --> P7_3
    P7_1 --> P7_4
    P7_1 --> P7_5
    P7_2 --> O7_1
    P7_3 --> O7_2
    P7_4 --> O7_3
    P7_5 --> O7_4
    O7_1 --> NEXT7
    O7_2 --> NEXT7
    O7_3 --> NEXT7
    O7_4 --> NEXT7
```

---

## Stage 7 — Steps `7.3b` & `7.6`: `eQuilibrator 3.0` Thermodynamics & Deep Resolution (`PASS`)

```mermaid
flowchart TD
    S76_TITLE["STAGE 7 - STEPS 7.3b & 7.6: Thermodynamics & Deep Resolution (PASS)"]

    subgraph IN76 ["INPUTS"]
        I76_1["stages/07_baseline/output/step01_medium/ (18 *.xml)"]
        I76_2["Stage 2 KEGG mapper TSVs (step02_ko_assignment/*.mapper.tsv)"]
        I76_3["Isolated eq_env (equilibrator-api 0.6.0 + MD5-verified Zenodo cache)"]
    end

    subgraph DO76 ["WHAT WAS DONE (stage07_step03b_equilibrator_dg.py + stage07_step06_deep_solve.py)"]
        P76_1["7.3b: Compute dG'0 & dG' across pH2=0.1-10000 Pa at 35 C & 55 C (9 core rxns, pH=7, I=0.15 M)"]
        P76_2["7.6A: Run loopless='cycleFreeFlux' FVA (0.95/0.90) on 18/18 key EX + mth full-genome (619 rxns)"]
        P76_3["7.6B: Cross-check 28 AUX + mbg (Gly+Ser) + B12/B7/B1 vs Stage 2 PGAP/KEGG KOs"]
        P76_4["7.6C: Run 14x3=42 NR/proxy uptake sweeps (incl. gsu biofilm vs planktonic)"]
        P76_5["7.6D: Trace mbg synthetic-lethal pair & gsu FUM_SOLO empty-GPR root cause"]
    end

    subgraph OUT76 ["OUTPUTS (stages/07_baseline/output/step06_deep_solve/)"]
        O76_1["step03b_equilibrator_dg_35C_55C.{tsv,md} (M1: 0.39-8.25 Pa at 35 C; 1.39-26.65 Pa at 55 C)"]
        O76_2["step06_loopless_cff_fva_18.{tsv,md} (231 rows; mth unbounded 31 -> 2 in 4.5 s)"]
        O76_3["step06_aux_ko_crosscheck_28.{tsv,md} (9 TRUE_AUX, 21 GAP, 4 B7 MASKED)"]
        O76_4["step06_nr_sensitivity_sweep.{tsv,md} (42 runs; solo gsu/pth hit L-Cys=-1.0 cap)"]
        O76_5["step06_mbg_and_gsu_diagnostics.md (mbg Gly+Ser; gsu rxn05938+rxn90057 gpr='')"]
    end

    NEXT76["Proceed to Stage 8 (Pairs + dG': SMETANA, SteadyCom, MIET vs DIET, EX_cpd00106=0)"]

    S76_TITLE --> I76_1
    S76_TITLE --> I76_2
    S76_TITLE --> I76_3
    I76_3 --> P76_1
    I76_1 --> P76_2
    I76_1 --> P76_3
    I76_2 --> P76_3
    I76_1 --> P76_4
    I76_1 --> P76_5
    P76_1 --> O76_1
    P76_2 --> O76_2
    P76_3 --> O76_3
    P76_4 --> O76_4
    P76_5 --> O76_5
    O76_1 --> NEXT76
    O76_2 --> NEXT76
    O76_3 --> NEXT76
    O76_4 --> NEXT76
    O76_5 --> NEXT76
```

---

## Stage 8 — Steps `8.0–8.5`: Namespace Harmonization, `SMETANA`, Two-Mode Coupling & `ΔG′` (`55/55` PASS)

```mermaid
flowchart TD
    S8_TITLE["STAGE 8 - STEPS 8.0-8.5: Pairs + dG' in MIET & DIET (55 Pairs PASS)"]

    subgraph IN8 ["INPUTS"]
        I8_1["stages/08_pairs_dg/input/models/ (18 symlinks to Stage 7.1 step01_medium/)"]
        I8_2["Stage 4 v2 pools: Pool A (6 ox x 8 meth = 48) + Pool B (1 x 3 = 3) + 4 H2-comp = 55"]
        I8_3["Isolated eq_env (equilibrator-api 0.6.0) + smetana 1.2.1 (SCIP MILP)"]
    end

    subgraph DO8 ["WHAT WAS DONE (code/stage08/)"]
        P8_0["8.0: Harmonize 2,166/2,204 (98.3%) ext mets -> e0; fix gme 283-rxn obj; Stage 7.6 hygiene"]
        P8_1["8.1: Run SMETANA MIP & MRO (SCIP MILP, min_g=0.01) across all 55 pairs"]
        P8_2["8.2: Run 110 coupled 1:1 equal-growth community solves (MIET vs DIET; H2/For=0 in DIET)"]
        P8_3["8.3: Classify every pair per mode (COOPERATIVE_STRONG / WEAK / NEUTRAL / COMP / INFEAS)"]
        P8_4["8.4: eQuilibrator 3.0 dG' (14 rxns x 2 T) + 4 DIET donor half-rxns (Prop/But/EtOH/Ac) + CO2/CH4"]
        P8_5["8.5: Enforce dG'<0 & cut 4 H2-comp pairs -> BOTH / MIET-only / DIET-only / NEITHER"]
    end

    subgraph OUT8 ["OUTPUTS (stages/08_pairs_dg/)"]
        O8_0["output/step00_harmonized/ (18 canonical e0 XMLs + map TSV)"]
        O8_1["output/step01_smetana/ (55/55 OK: OX_METH MIP=4.71 MRO=0.224 vs H2_COMP MRO=0.453)"]
        O8_2["output/step02_coupling/ (104/110 FEASIBLE; gme+mba DIET 23.1x jump: mu=0.0996, e-=68.1)"]
        O8_3["output/step03_classification/ (MIET: 24 strong; DIET: 21 strong; 4 H2-comp each)"]
        O8_4["output/step04_dg/ (26/28 nominal dG'<0; exact Hess closure @ E_conduit=-0.30 V)"]
        O8_5["output/step05_decisions/ (2 BOTH, 3 DIET-only, 17 MIET-only, 29 NEITHER, 4 CUT_H2_COMP)"]
    end

    NEXT8["Proceed to Stage 9 (GATE 2: SteadyCom variable ratios, sweeps, LOO, CCI, validity tests)"]

    S8_TITLE --> I8_1
    S8_TITLE --> I8_2
    S8_TITLE --> I8_3
    I8_1 --> P8_0
    P8_0 --> P8_1
    I8_2 --> P8_1
    I8_3 --> P8_1
    P8_0 --> P8_2
    P8_2 --> P8_3
    P8_1 --> P8_3
    I8_3 --> P8_4
    P8_3 --> P8_5
    P8_4 --> P8_5
    P8_0 --> O8_0
    P8_1 --> O8_1
    P8_2 --> O8_2
    P8_3 --> O8_3
    P8_4 --> O8_4
    P8_5 --> O8_5
    O8_1 --> NEXT8
    O8_4 --> NEXT8
    O8_5 --> NEXT8
```

---

## Stage 8 — Step `8.6`: Exact `SteadyCom`, Conserved `e_diet`, Operating Box & `55 °C` van 't Hoff (`PASS`)

```mermaid
flowchart TD
    S86_TITLE["STAGE 8 - STEP 8.6: All 6 Stage 8 Problems Resolved (PASS)"]

    subgraph IN86 ["INPUTS"]
        I86_1["step00_harmonized/ (18 e0 XMLs) + step01_smetana_mip_mro_55.tsv"]
        I86_2["Step 8.2 trace revealing uncoupled e_diet + mcj CO/Val/Leu shuttle"]
        I86_3["Literature dH0_r (Thauer 1977; Amend & Shock 2001) + eq_env"]
    end

    subgraph DO86 ["WHAT WAS DONE (stage08_step06_steadycom_and_resolve.py + thermo_vant_hoff.py)"]
        P86_1["8.6A: Fix e_diet conservation in e_diet_pool (max |v_a+v_b|=3.55e-15); block CO & cap AA/Vit +-0.05"]
        P86_2["8.6A: Exact SteadyCom (Chan 2017) variable X_i in [0.05,0.95], mu>=0.001 across 110 runs"]
        P86_3["8.6B: Sweep 35 C operating box (pH2 & [Formate]) -> 28/28 exergonic box"]
        P86_4["8.6B: Compute 55 C van 't Hoff dG0' & pH2 crit vs equilibrator-api 0.6.0 (7 rxns)"]
        P86_5["8.6A: Audit all 38 unmapped BiGG-only mets (0 central AD/syntrophy/AA/vit gaps)"]
    end

    subgraph OUT86 ["OUTPUTS (stages/08_pairs_dg/output/step06_resolved/)"]
        O86_1["step06_steadycom_110.tsv (99/110 FEASIBLE; all 6 mac/mba MIET & swo/pth recovered!)"]
        O86_2["step06_pair_decisions_resolved.{tsv,md} (12 BOTH, 36 MIET-only, 3 NEITHER, 4 CUT_H2_COMP)"]
        O86_3["step06_thermo_operating_box.{tsv,md} (35 C: pH2 0.39-4.85 Pa, [For]<=3.99 uM)"]
        O86_4["step06_vant_hoff_55C_comparison.{tsv,md} (M1 bias -0.05 kJ; M4f -14.52; M5 -6.52)"]
        O86_5["step06_unmapped_38_bigg_audit.tsv (0 core gaps; mth ni2_e trace note)"]
    end

    NEXT86["Proceed to Stage 9 (GATE 2: 3-5 member SteadyCom, sweeps, LOO, CCI, validity tests)"]

    S86_TITLE --> I86_1
    S86_TITLE --> I86_2
    S86_TITLE --> I86_3
    I86_2 --> P86_1
    I86_1 --> P86_2
    P86_1 --> P86_2
    I86_3 --> P86_3
    I86_3 --> P86_4
    I86_1 --> P86_5
    P86_2 --> O86_1
    P86_2 --> O86_2
    P86_3 --> O86_3
    P86_4 --> O86_4
    P86_5 --> O86_5
    O86_2 --> NEXT86
    O86_3 --> NEXT86
    O86_4 --> NEXT86
```

---

## Stage 9 (GATE 2) — Steps `9.1–9.4`: Candidate Gating, `PyCoMo 0.3.0`, Tier A `SteadyCom` & Tier B Sweeps (`PASS`)

```mermaid
flowchart TD
    S9_TITLE["STAGE 9 - STEPS 9.1-9.4: Tier A (3,075) & Tier B (10,200 LHS) PASS"]

    subgraph IN9 ["INPUTS"]
        I9_1["Stage 4.7 frozen list (2,659 consortia: 2,652 Pool A + 7 Pool B)"]
        I9_2["Stage 8.0-8.6 harmonized e0 GEMs, SMETANA MIP/MRO, SteadyCom pairs & dG' box"]
    end

    subgraph DO9 ["WHAT WAS DONE (code/stage09/)"]
        P9_1["9.1: Lock X_min=0.05, nominal feed (67 e-), 35/55 C dG' box; gate MIET/DIET & tag 4 PDF ctrls"]
        P9_2["9.2: Build 16 official PyCoMo 0.3.0 SBML L3V1 FBCv2 community models (0 libsbml errors)"]
        P9_3["9.3: Tier A exact SteadyCom across 3,075 solves (8 cores, conserved e_diet_pool, r_M*>0)"]
        P9_4["9.4: Tier B on core51: 5 OAT x 7 (1,575 rows) + 200-pt LHS (10,200 evals, seed=42) + DIET>MIET"]
    end

    subgraph OUT9 ["OUTPUTS (stages/09_gate2/)"]
        O9_1["step01_candidates/ (2,645 A-MIET, 7 B-MIET, 423 A-DIET pure, 7 cut, 4/4 pos ctrls)"]
        O9_2["step02_community_models/ (16 PyCoMo XMLs: 4 ctrls + TOP MIET/DIET + TOP2 Pool B, 0 err)"]
        O9_3["step03_tier_a/ (2,538 A-MIET, 398 A-DIET, 7 B-MIET feasible; err<=4.31e-14; 599/51 kept)"]
        O9_4["step04_tier_b/ (mean S=0.9184; gme+mba DIET S=1.000; DIET mu*=0.1116 > MIET 0.0774 @ <=40 e-)"]
    end

    NEXT9["Next: Stage 9 Steps 9.5-9.9 (LOO d_i, full CCI, FVA window, validity tests, GATE 2)"]

    S9_TITLE --> I9_1
    S9_TITLE --> I9_2
    I9_1 --> P9_1
    I9_2 --> P9_1
    P9_1 --> P9_3
    P9_3 --> P9_2
    P9_3 --> P9_4
    P9_1 --> O9_1
    P9_2 --> O9_2
    P9_3 --> O9_3
    P9_4 --> O9_4
    O9_3 --> NEXT9
    O9_4 --> NEXT9
```

---

## Stage 9 (GATE 2) — Steps `9.5–9.9`: LOO `Δ_i`, Full `CCI`, FVA Windows, Validity Tests & `GATE 2` (`PASS`)

```mermaid
flowchart TD
    S9B_TITLE["STAGE 9 - STEPS 9.5-9.9: LOO, CCI, FVA, Stop-Check C & GATE 2"]

    subgraph IN9B ["INPUTS"]
        I9B_1["step03_tier_a_core51.tsv (51 core survivors) + step04_lhs_200_summary.tsv (S)"]
        I9B_2["step03_tier_a_all_3075.tsv (random null & T1) + Stage 2.8 carrier sets"]
    end

    subgraph DO9B ["WHAT WAS DONE (code/stage09/stage09_step05..09_*.py)"]
        P9_5["9.5: Run 200 LOO member knockouts (SteadyCom, 15s) -> Robustness R & SPOFs"]
        P9_6["9.6: Compute CCI (0.2x5), C-G Pareto front & 20-weight grid (Kendall tau)"]
        P9_7["9.7: Compute SteadyCom FVA abundance windows (X_min-X_max & CH4 @ 0.95/0.90 mu*)"]
        P9_8["9.8: Run T1/T1b pos ctrls, T2/T2b neg ctrls, T3 1000x null, T4 tau, T5 redundancy"]
        P9_9["9.9: Apply 5 GATE 2 criteria per member across 9 shortlisted & benchmark consortia"]
    end

    subgraph OUT9B ["OUTPUTS (stages/09_gate2/ & analysis/stop_check_C.txt)"]
        O9_5["step05_loo/ (200 rows, mean R=0.6383; 02155 re-check INFEASIBLE/stiff)"]
        O9_6["step06_cci/ (DIET #1 01536 CCI=0.9094 [20/20]; MIET #1 01147 0.8688 [17/20]; tau=0.7995)"]
        O9_7["step07_fva/ (24 consortia, 246 window rows @ 0.95/0.90 mu*)"]
        O9_8["step08_validity/ + stop_check_C.txt (T2 14/14, T3 7/8, T4 tau=0.800, T5 41/41; T1 acetate note)"]
        O9_9["step09_gate2/ (9 consortia, 31 members: 26 KEEP, 5 KEEP_WITH_FLAG, 0 DROP -> PASS)"]
    end

    NEXT9B["Proceed to Stage 10 (optional DIET structure) & Stage 11 (dFBA dynamic runs)"]

    S9B_TITLE --> I9B_1
    S9B_TITLE --> I9B_2
    I9B_1 --> P9_5
    P9_5 --> P9_6
    I9B_1 --> P9_6
    P9_6 --> P9_7
    P9_6 --> P9_8
    I9B_2 --> P9_8
    P9_5 --> P9_8
    P9_7 --> P9_9
    P9_8 --> P9_9
    P9_5 --> O9_5
    P9_6 --> O9_6
    P9_7 --> O9_7
    P9_8 --> O9_8
    P9_9 --> O9_9
    O9_9 --> NEXT9B
```

---

## Stage 9 — Step 9.10: Resolution of All 5 Stage 9 Critiques

```mermaid
flowchart TD
    S910_TITLE["Stage 9 — Step 9.10: Critique Resolution & Risk-Adjusted Audit"]

    subgraph IN910 ["INPUTS (preserved step01..09 snapshots)"]
        I910_1["step02_community_models/ (PyCoMo 0.3.0 SBMLs) & step05_loo/ (02155)"]
        I910_2["step03_tier_a/ + step06_cci/ + step08_validity/ + stop_check_C.txt"]
    end

    subgraph PROC910 ["PROCESS (code/stage09/stage09_step10_resolve_all.py)"]
        P910_1["02155 MIET/DIET: GLPK presolve=True vs presolve=False (30 s)"]
        P910_2["T2 leak trace: AA/Vit=-0.05 vs -0.005 vs 0.0 + 4 winners @ -0.005"]
        P910_3["T1c guild-matched K=2 & T1d +M5 triads (strict T1 kept 0/4 FAIL)"]
        P910_4["T3 exact finite-sample stats (n_pop=12 vs min n=21 for strict >p95)"]
        P910_5["CCI_adj flag-penalty matrix (0.00 / -0.05 / -0.10 per flagged strain)"]
    end

    subgraph OUT910 ["OUTPUTS (stages/09_gate2/output/step10_resolved/ & analysis/)"]
        O910_1["step10_02155_multisolver.tsv (MIET mu*=0.07390, CH4=7.4542; DIET 0.11160)"]
        O910_2["step10_t2_trace_and_tightened.tsv (AA=-0.005: 3/3 INFEAS; 4/4 winners OK)"]
        O910_3["step10_t1c_t1d_controls.tsv (T1c 2/4 #1; T1d +M5 3/3 2.01-2.91x)"]
        O910_4["step10_t3_exact_stats.tsv (7/8 PASS + 1 n=12 tie rank 1/12)"]
        O910_5["step10_cci_flag_penalty_matrix.md (DIET 01536/00615; MIET 01532)"]
        O910_A["step10_resolution_audit.txt + aligned stop_check_C.txt"]
    end

    NEXT910["Carry #1 CCI & zero-flag strict KEEP (01532, 00615) into Stage 11 dFBA @ AA/Vit=-0.005"]

    S910_TITLE --> I910_1
    S910_TITLE --> I910_2
    I910_1 --> P910_1
    I910_1 --> P910_2
    I910_2 --> P910_3
    I910_2 --> P910_4
    I910_2 --> P910_5
    P910_1 --> O910_1
    P910_2 --> O910_2
    P910_3 --> O910_3
    P910_4 --> O910_4
    P910_5 --> O910_5
    O910_1 --> O910_A
    O910_2 --> O910_A
    O910_3 --> O910_A
    O910_4 --> O910_A
    O910_5 --> O910_A
    O910_A --> NEXT910
```

---

## Stage 9 — Step 9.11: Negative-Abundance Fix, Timeout Classification & Reproducibility Audit

```mermaid
flowchart TD
    S911_TITLE["Stage 9 — Step 9.11: Bounds, Solver Status & Integrity Audit"]

    subgraph IN911 ["INPUTS (step03/05/07 snapshots + Stage 8.6)"]
        I911_1["step03_tier_a_all_3075.tsv (25 floor viol / 14 <0; 132 non-opt)"]
        I911_2["step05_loo_members_detail.tsv (6 non-opt) & step06_steadycom_110.tsv (11 non-opt)"]
        I911_3["step07_feasible_abundance_windows.tsv (mixed X & CH4_flux cols)"]
    end

    subgraph PROC911 ["PROCESS (code/stage09/stage09_step11_fix_abundances_and_timeouts.py)"]
        P911_1["Upgrade stage09_community_core.py: GLPK presolve=True, timeout=30s + classify_lp_solution()"]
        P911_2["Re-solve 25 floor viol + 132 Tier A + 6 LOO + 11 Stage 8.6 rows"]
        P911_3["Split FVA fractions [0,1] vs CH4_flux mmol/gDW/h; recompute LOO R/CCI & T1/T3"]
        P911_4["Publish validation_status_matrix, decision_log, REPRODUCIBILITY & SHA256SUMS (Stage 3 untouched)"]
    end

    subgraph OUT911 ["OUTPUTS (step11_repaired/ & analysis/)"]
        O911_1["step11_tier_a_all_3075_validated.tsv (0 neg X, 0 bound viol, 125/132 recovered, 7 TIME_LIMIT)"]
        O911_2["step11_loo_corrected_cci.tsv (02154 R 0.7037->0.9037, CCI 0.9097 tie w/ 01536!)"]
        O911_3["step11_abundance_windows_fractions_only.tsv (198) + step11_ch4_flux_windows.tsv (48)"]
        O911_4["validation_status_matrix.md + REPRODUCIBILITY.md + STAGE_03_TO_09_SHA256SUMS.txt"]
    end

    NEXT911["Strict Verdict: STOP_CHECK_C_FAIL_STRICT_T1 | GATE 2 CONDITIONAL_HOLD_PENDING_T1_AND_SAFETY"]

    S911_TITLE --> I911_1
    S911_TITLE --> I911_2
    S911_TITLE --> I911_3
    I911_1 --> P911_1
    I911_2 --> P911_1
    P911_1 --> P911_2
    I911_3 --> P911_3
    P911_2 --> P911_3
    P911_3 --> P911_4
    P911_2 --> O911_1
    P911_3 --> O911_2
    P911_3 --> O911_3
    P911_4 --> O911_4
    O911_1 --> NEXT911
    O911_2 --> NEXT911
    O911_3 --> NEXT911
    O911_4 --> NEXT911
```

---

## Stage 10 (Optional): DIET Machinery, Structure & Competence Check (`10.1–10.5`)

```mermaid
flowchart TD
    S10_TITLE["Stage 10 (Optional): DIET Structure & Competence Check (PDF p. 19)"]

    subgraph IN10 ["INPUTS (Stages 2.4-2.6, 5.7, 9)"]
        I10_1["Stage 2.4 PilA / multi-CxxCH / 2.4u + PGAP ±5 Rnf/Hyd operons"]
        I10_2["Stage 2.5 AFDB PDBs (17 reused) & Stage 2.6 Foldseek (16 reused)"]
        I10_3["8 shortlisted Pool A DIET strains + 3 ref wired strains"]
    end

    subgraph PROC10 ["PROCESS (code/stage10/stage10_step01..05_*.py)"]
        P10_1["10.1: Pull PilA-like, multi-CxxCH & ±5 operon hypotheticals (132)"]
        P10_2["10.2: UniProt + AFDB API PDB retrieval & CA pLDDT check (no local ColabFold)"]
        P10_3["10.3: Foldseek API pdb100+afdb_swissprot (pLDDT>=70 only, polite 429 backoff)"]
        P10_4["10.4: Prepilin e-pili metrics & CxxCH INFERRED 3D spacing (no heme placed)"]
        P10_5["10.5: Grade strains (PDF p. 19 cap: max 'partial' without ColabFold)"]
    end

    subgraph OUT10 ["OUTPUTS (stages/10_diet_structure/)"]
        O10_1["step01_candidates/ (132 cands: 101 shortlist, 31 ref)"]
        O10_2["step02_structures/ (86 pLDDT>=70, 10 <70 skip, 36 pending ColabFold)"]
        O10_3["step03_foldseek/ (77 searched, 557 hits, 51 high-conf; 1 ref URLError)"]
        O10_4["step04_metrics/ (23 pilins: 3 4/4 e-pili; 71 cyts: 51 inferred spacing)"]
        O10_5["step05_competence/ (8/8 shortlist: 6 partial, 2 unsupported)"]
    end

    NEXT10["Proceed to Stage 11 dFBA (structure support ONLY; never replaces Stage 12 Meas. 5)"]

    S10_TITLE --> I10_1
    S10_TITLE --> I10_2
    S10_TITLE --> I10_3
    I10_1 --> P10_1
    I10_3 --> P10_1
    P10_1 --> P10_2
    I10_2 --> P10_2
    P10_2 --> P10_3
    I10_2 --> P10_3
    P10_1 --> P10_4
    P10_2 --> P10_4
    P10_3 --> P10_5
    P10_4 --> P10_5
    P10_1 --> O10_1
    P10_2 --> O10_2
    P10_3 --> O10_3
    P10_4 --> O10_4
    P10_5 --> O10_5
    O10_5 --> NEXT10
```

---

## Stage 11: Dynamic `dFBA` Simulations, Gas–Liquid `kLa` & COD Balance (`11.1–11.6`)

```mermaid
flowchart TD
    S11_TITLE["Stage 11: Dynamic dFBA, kLa & COD Balance (PDF pp. 19-20)"]

    subgraph IN11 ["INPUTS (Stages 4.5, 8.0, 9.11, 10)"]
        I11_1["stage11_config.json (13 runs, 3200 mgCOD/L, AA/Vit=-0.005, GLPK pre=True)"]
        I11_2["18 harmonized SBML GEMs + 109-DOI Monod defaults"]
    end

    subgraph PROC11 ["PROCESS (code/stage11/stage11_step01..06_*.py)"]
        P11_1["11.1: Lock 13-run slate (6 champs, 1 sub, 3 2M ctrls, 3 neg ctrls)"]
        P11_2["11.2: Sander 2015 Henry's law & kLa*(C*-CL) for H2/CH4/CO2"]
        P11_3["11.3: Biomass-weighted unscaled dFBA LP + ATPM starvation slack"]
        P11_4["11.4: Stiff scipy Radau ODE (Batch 0-120 h, CSTR 0-240 h @ D=0.02)"]
        P11_5["11.5: 16 scenarios (mixes, dietCap, +500 Pa H2 pulse, KO) + 12 OAT"]
        P11_6["11.6: Exact COD/C balance + Buswell check + runnable .ipynb"]
    end

    subgraph OUT11 ["OUTPUTS (stages/11_dynamics/ & code/stage11/)"]
        O11_1["step01_config/ (stage11_config.json, 13-run slate)"]
        O11_2["step02_gas_liquid/ (9/9 Radau checks, err=1.78e-15)"]
        O11_3["step03_04_dfba/ (26 CSVs, max COD err 0.0004%, C err 0.0003%, 26/26 ctrl)"]
        O11_5["step05_scenarios/ (top driver CSTR_D_h1=52.84%; DIET 0% drop on H2 pulse)"]
        O11_6["step06_balances/ + stage11_dfba_walkthrough.ipynb (all cells PASS)"]
    end

    NEXT11["Proceed to Stage 12: rebuildable consortium spec + 7 bench falsification tests"]

    S11_TITLE --> I11_1
    S11_TITLE --> I11_2
    I11_1 --> P11_1
    P11_1 --> P11_2
    I11_2 --> P11_3
    P11_2 --> P11_3
    P11_3 --> P11_4
    P11_4 --> P11_5
    P11_4 --> P11_6
    P11_5 --> P11_6
    P11_1 --> O11_1
    P11_2 --> O11_2
    P11_4 --> O11_3
    P11_5 --> O11_5
    P11_6 --> O11_6
    O11_6 --> NEXT11
```

---

## Stage 11b (`11.7–11.8`): Remediated Non-Circular `dFBA` & Independent Validation

```mermaid
flowchart TD
    S11B_TITLE["Stage 11b (11.7-11.8): P0/P1 Fixes & Independent Validation"]

    subgraph IN11B ["INPUTS (preserved step01..06 snapshots + SBML GEMs)"]
        I11B_1["18 harmonized SBML GEMs -> exact pre-dFBA biomass (e-, C) factors"]
        I11B_2["109-DOI strain_kinetics (Ks/mu_max) + Stage 8.6B exact p_crit"]
    end

    subgraph PROC11B ["PROCESS (stage11_step07_remediated_dfba.py & step08_independent_validation.py)"]
        P11B_1["11.7: Non-circular COD/C, uncapped Buswell, zero-floor dG', 1 atm CSTR vent, R13a/b, VFA_NO_AC, kLa MIET, dt=2..0.25"]
        P11B_2["11.8: Dynamic assertions (0 hardcoded PASS), CSV reconciliation, FVA cmp, executed notebook v2"]
    end

    subgraph OUT11B ["OUTPUTS (step07_remediated/, step08_independent_validation/, walkthrough_v2.ipynb)"]
        O11B_1["step07_biomass_cod_c_factors.tsv (18/18 exact, 1.242-1.480 gCOD/gDW)"]
        O11B_2["step07_all_simulations_summary.tsv (57 sims, indep COD<=0.0273%, C<=0.0065%, 0 LP/ODE fails)"]
        O11B_3["step07_convergence_study.md (DIET 0.028%; MIET 20.7% on-off p_crit note!)"]
        O11B_4["stage11b_independent_validation_report.md (PASS=55, TRACE_AA_NOTE=2, FAIL=0; 29/29 CSV; 4/4 nb)"]
    end

    NEXT11B["Proceed to Stage 12: rebuildable consortium spec + 7 bench falsification tests"]

    S11B_TITLE --> I11B_1
    S11B_TITLE --> I11B_2
    I11B_1 --> P11B_1
    I11B_2 --> P11B_1
    P11B_1 --> O11B_1
    P11B_1 --> O11B_2
    P11B_1 --> O11B_3
    O11B_2 --> P11B_2
    P11B_2 --> O11B_4
    O11B_4 --> NEXT11B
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
| **2.4u** | **Upgraded 6-Step** | `code/stage02/stage02_step04_upgraded_protocol.py` (UniProt `SignalP`/`TM`/`Pfam`/`InterPro` + Kyte-Doolittle fallback + `±5` same-strand operon + strict `E≤1e-5`/`qcov≥0.70` + `son` veto) -> `output/step04_upgraded_protocol/` (`757` strict -> `716` KEEP -> `39` `DIET_cluster` -> `7` `putative_structure_recovered(*)`, `6` FP rejected); `analysis/step04_upgraded_protocol_audit.txt` (**PASS**) |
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
| **3.2** | **Inputs** | Official ABRicate VFDB (`35,165` translated proteins, SHA-256 `3fb69702...`); 27 PGAP `.faa`/`.gff3` |
| **3.2** | **Script** | `code/stage03/stage03_step02_vfdb_diamond.py` (`diamond 2.2.9 blastp --sensitive`) |
| **3.2** | **Outputs** | `output/step02_vfdb/vfdb_strict_hits_80_80.tsv` (662), `vfdb_all_hits_relaxed.tsv` (1,246), `vfdb_strain_summary.tsv`/`.md`, `analysis/step02_vfdb_audit.txt` (**PASS; 0 toxins/T3SS in all 21 Pool A/B**) |
| **3.1, 3.3–3.8** | **SKIPPED** | Remaining Stage 3 screens (`CARD`, `AMRFinderPlus`, `BacMet`, `geNomad`, `antiSMASH`, `QS`) skipped by user decision |
| **4.1** | **Inputs** | `stages/04_filter/raw-data/physiology_literature_27_strains.tsv`; `step07_master_genome_inventory.tsv` |
| **4.1** | **Script** | `code/stage04/stage04_step01_to_04_filter.py` |
| **4.1** | **Outputs** | `output/step01_oxygen_split.tsv` (23 A/B candidates, 4 Pool C); `analysis/step01_oxygen_split_audit.txt` (**PASS**) |
| **4.2** | **Inputs** | `step01_oxygen_split.tsv`; `config/pipeline_config.json` (`35 °C / 308 K`, `55 °C / 328 K`) |
| **4.2** | **Script** | `code/stage04/stage04_step01_to_04_filter.py` (nearest-`Topt` tie-break for `mthr`) |
| **4.2** | **Outputs** | `output/step02_temperature_split.tsv` & `step02_pools_after_temp.md` (A=18, B=4, C=4, `rfr` excl.); `analysis/step02_temperature_split_audit.txt` (**PASS**) |
| **4.3** | **Inputs** | `step02_temperature_split.tsv`; `physiology_literature_27_strains.tsv` (`pH`, `NaCl`) |
| **4.3** | **Script** | `code/stage04/stage04_step01_to_04_filter.py` |
| **4.3** | **Outputs** | `output/step03_ph_salinity_check.tsv` (0 pH fails; salinity clash flagged); `analysis/step03_ph_salinity_audit.txt` (**PASS**) |
| **4.4** | **Inputs** | Stage 2 `step08_carrier_sets.tsv`, `step08_m5_physiology_flags.tsv`, `step08_m6b_eet_machinery.tsv`; cited substrates |
| **4.4** | **Script** | `code/stage04/stage04_step01_to_04_filter.py` |
| **4.4** | **Outputs** | `output/step04_donor_substrate_capability.tsv` & `.md` (**Pool A: 8 ox × 9 meth; Pool B: 1 ox × 3 meth**); `analysis/step04_substrate_capability_audit.txt` (**PASS**) |
| **4.5** | **Inputs** | `stages/04_filter/raw-data/step45_verified_kinetics_109doi.xlsx` (4 sheets, `109` unique DOIs, SHA-256 `de73e8d6...`); `step08_m5_physiology_flags.tsv` |
| **4.5** | **Script** | `code/stage04/stage04_ingest_109doi_and_verify.py` + `stage04_update_with_109doi.py` |
| **4.5** | **Outputs** | `output/step05_kinetics_h2_acetate.tsv` (27/27, `22` `mu_max`, `mba/mcj` `Ks=3.83×`/`thr=168.57×`); `raw-data/{step45_affinity_comparison,bioaugmentation_diet_params,verified_sources_109_dois}.tsv`; `analysis/step05_kinetics_audit.txt` (**PASS v2**) |
| **4.6** | **Inputs** | Stage 3 Step 3.2 `vfdb_strain_summary.tsv`; 109-DOI workbook `BSL` column |
| **4.6** | **Script** | `code/stage04/stage04_update_with_109doi.py` |
| **4.6** | **Outputs** | `output/step06_stage3_flags_status.tsv` (27 rows: **`0` BSL-2 & `0` strict VFDB hits in 18 A+B**); `analysis/step06_stage3_flags_audit.txt` (**3.2 + BSL PASS; 3.1/3.3–3.8 SKIPPED**) |
| **4.7** | **Inputs** | 109-DOI pools (**Pool A: `6 ox × 8 meth`; Pool B: `1 ox × 3 meth`**); Stage 2 `C_m` (Addendum `v1.1`), catabolic `M5`, `M6b` EET |
| **4.7** | **Script** | `code/stage04/stage04_update_with_109doi.py` (`itertools`; `v1` kept in `v1_pre_109doi/`; PDF `10×9==12,495` & `Pool B==7` PASS) |
| **4.7** | **Outputs** | `output/step07_candidate_consortia.tsv` (**2,659**: `2,652` Pool A [`742` strict `KEEP`-only] + `7` Pool B); `step07_candidate_consortia_summary.md`; `analysis/step07_consortia_enumeration_audit.txt` (**PASS v2**) |
| **4.8** | **Inputs** | All Stage 4 Steps `4.1–4.7` outputs + 109-DOI workbook + Step 3.2 VFDB |
| **4.8** | **Script** | `code/stage04/stage04_update_with_109doi.py` (21/21 deliverable check + `v1 → v2` diff) |
| **4.8** | **Outputs** | `output/step08_final_pools_A_B_C.tsv`; `step08_exclusion_ledger.tsv`/`.md` (`14 A + 4 B + 5 C + 4 excl = 27/27`); `step08_v1_vs_v2_diff.md`; `analysis/step08_stage4_completion_audit.txt` (**STAGE 4 v2 COMPLETE — PASS**) |
| **5.1** | **Inputs** | BiGG (`iAF987`, `iAF692`), BioModels (`iMTD22IC`, `iRM588`, `iAF987_2022`), `opencobra` (`iMB745`, `iJS747`, `iVS941`), `PhysiCelldFBA` (`iMG746`), `microbialSim` (`iSfu648`, `iMhu428`) |
| **5.1** | **Script** | `code/stage05/stage05_step01_published_gems.py` (`gem_carveme` native `arm64` env: `cobra 0.32.1`, `libsbml 5.21.1`) |
| **5.1** | **Outputs** | `output/step01_published/` (`7` SBML L3 FBC v2: `gme, gsu, sfu, mac, mba, mhu, mth`; rejected `iJS747` & `iVS941`); `analysis/step01_published_gems_audit.txt` (**PASS**) |
| **5.2** | **Inputs** | `4` non-published Bacteria (`dpr, sat` gramneg; `swo, pth` grampos) + `gsu` benchmark vs 2006 `iRM588`; PGAP `.faa`; `gapseq` `Bacteria` DB (`1.0G`, MD5 verified) |
| **5.2** | **Scripts** | `code/stage05/run_carveme_batch.sh` (`CarveMe 1.6.6`, `SCIP`) + `code/stage05/run_gapseq_batch.sh` (`gapseq 2.1.0`, `diamond`) + `stage05_compare_and_select.py` |
| **5.2** | **Outputs** | `gapseq` wins **`dpr` (`93.5/88.1`), `pth` (`92.2/89.4`), `swo` (`91.3/88.6`)**; `CarveMe` edges **`sat` (`92.9/92.6`)** & **`gsu` (`95.6/95.0` vs `iRM588` `38.3`)** |
| **5.3** | **Inputs** | `7` non-published Archaea (`mbg, mcj, metz, mfi, mma, mthr, mvc`); PGAP `.faa`; `gapseq` `Archaea` DB (`55M`, MD5 verified) |
| **5.3** | **Scripts** | Same batch scripts (`-u archaea` vs `-t Archaea -b archaea`) + `stage05_compare_and_select.py` |
| **5.3** | **Outputs** | **`gapseq 2.1.0` wins `7/7` (`95.0–96.9` vs `CarveMe` `56.3–68.0`):** `MCR/MTR/Hdr=YES`, `5/5` cofactors, `CH4=YES`, `100%` Cbal, `0` ATP loops; `output/step03_selected/` (`18/18` SBML L3 FBC v2 + `SHA256SUMS.txt`) |
| **5.4** | **Inputs** | `output/step03_selected/` (`11` archaeal GEMs); Stage 0 `M4`/`M5` + Stage 4.5 109-DOI guilds |
| **5.4** | **Script** | `code/stage05/stage05_step04_methanogenesis_curation.py` (`orig_obj` fixed before objective switch) |
| **5.4** | **Outputs** | `output/step04_curated/` (`18` SBMLs + `step04_methanogenesis_curation.tsv`/`.md`); `analysis/step04_methanogenesis_audit.txt` (**`11/11` `MCR+HDR`, `10/11` `5/5` cof, `5` clean / `6` flagged**) |
| **5.5** | **Inputs** | `output/step02_carveme/` (`12`); `output/step03_gapseq/` (`12`); `stage5_18_models_manifest.tsv` |
| **5.5** | **Script** | `code/stage05/stage05_step05_06_diff_and_curate.py` |
| **5.5** | **Outputs** | `output/step05_06_diff/step05_second_reconstruction_log.tsv`/`.md`; `analysis/step05_second_reconstruction_audit.txt` (**`12/18` dual-built; `6` published primary**) |
| **5.6** | **Inputs** | `12` paired `CarveMe` (BiGG) vs `gapseq` (ModelSEED) SBMLs; `18` selected GEMs |
| **5.6** | **Script** | `code/stage05/stage05_step05_06_diff_and_curate.py` (4-digit EC + name + locus-tag + 15-exchange map) |
| **5.6** | **Outputs** | `step06_carveme_vs_gapseq_diff.tsv`, `step06_diff_and_curation_todo.md`, `step06_exchange_id_map_18_models.tsv`/`.md` (**`10 ModelSEED + 7 BiGG + 1 KEGG`**); `analysis/step06_diff_audit.txt` (**PASS**) |
| **5.7** | **Inputs** | `output/step04_curated/` (`18` SBMLs); Stage 2.8 `M6b` (`5` donors) + Stage 4.5 DIET (`6` acceptors) |
| **5.7** | **Script** | `code/stage05/stage05_step07_08_eet_and_save.py` (`EX_e_diet=(0,0)` OFF; atom/charge/ATPM checks) |
| **5.7** | **Outputs** | `output/step07_eet/step07_diet_e_bookkeeping.tsv`/`.md`; `analysis/step07_eet_bookkeeping_audit.txt` (**`5` donors, `6` acceptors, `7` MIET-only; `11/11` atom-bal; `9/11` stored `ΔQ=0`, `mac`/`mba` legacy zero-charge flagged; `0` new ATP loops**) |
| **5.8** | **Inputs** | `18` curated + DIET-wired models (`Steps 5.4, 5.7`) |
| **5.8** | **Script** | `code/stage05/stage05_step07_08_eet_and_save.py` (`libsbml` L3V1 FBCv2 + round-trip + biomass + SHA-256) |
| **5.8** | **Outputs** | `output/step08_final_models/` (`18 *.xml` + `SHA256SUMS.txt` OK + manifest TSV/MD); `analysis/step08_stage5_completion_audit.txt` (**STAGE 5 COMPLETE — `18/18` PASS**) |
| **5.9** | **Inputs** | `output/step08_final_models/` (untouched v1); `gapseq` `gsu, sat, mhu, sfu`; BiGG charge refs + API cache |
| **5.9** | **Scripts** | `code/stage05/run_gapseq_mhu_sfu.sh` + `code/stage05/stage05_step09_remediate_all.py` |
| **5.9** | **Outputs** | `output/step09_remediated/` (`18 *.xml`, `SHA256SUMS.txt` OK, benchmark/charge/guild/exchange TSVs, `step09_remediation_summary.md`); `analysis/step09_remediation_audit.txt` (**`18/18` `ATPM=0`, `18/18` `0` SBML err, `18/18` biomass `0.02–0.22 h⁻¹`, `11/11` `DIET ΔQ=0`, `11/11` `5/5` cof, `11/11` guild PASS, `14 ModelSEED + 4 BiGG`**) |
| **6.1** | **Inputs** | `stages/06_qc/input/models/` (`18` symlinks to `step09_remediated/`); isolated `memote_env` (`memote 0.17.0`, `cobra 0.32.1`, `glpk`; `code/envs/memote_env_from_history.yml`) |
| **6.1** | **Script** | `code/stage06/stage06_step01_memote_before.py` (5 parallel workers, full test suite, JSON parser incl. EGC dicts) |
| **6.1** | **Outputs** | `output/step01_memote_before/` (`18` standalone HTMLs `3.7–4.1 MB`, summary TSV/MD, `388` flagged issues); `analysis/step01_memote_before_audit.txt` (**`18/18` PASS, `18/18` stoich passed; `15/18` `88.43–89.53%`, `mth` `84.98%`, `mac` `41.09%`, `mba` `41.76%`**) |
| **6.2** | **Inputs** | `stages/06_qc/input/models/*.xml`; `mba` (`iMG746`) formula ref; BiGG universe; Step 6.1 flagged issues |
| **6.2** | **Script** | `code/stage06/stage06_step02_mass_charge_repair.py` (`147` chemistry-verified edits; excludes biomass pseudo-rxns & `e_diet*` from metabolic %) |
| **6.2** | **Outputs** | `output/step02_repaired/` (`18 *.xml`, `SHA256SUMS.txt` `18/18 OK`, `step02_repair_log.tsv`, `step02_before_vs_after_balance.{tsv,md}`, `0` residual rows); `analysis/step02_mass_charge_repair_audit.txt` (**`18/18` `100.00%` Mbal & Cbal, `0` SBML err, `18/18` `μ>0`**) |
| **6.3** | **Inputs** | `output/step02_repaired/*.xml` (`18/18` L3V1 FBCv2) |
| **6.3** | **Script** | `code/stage06/stage06_step03_energy_cycles.py` (canonicalize `(-X,0)→(0,+X)` + `MEMOTE-CBS` check + `15`-sink Fritzemeier EGC audit across `Mode A/B/C`) |
| **6.3** | **Outputs** | `output/step03_cycles/` (`18 *.xml`, `SHA256SUMS.txt` `18/18 OK`, `1,133` flipped rxns log, `MEMOTE-CBS` `46→0`, `step03_egc_matrix_18x_modes.{tsv,md}`, `0` cycle rows); `analysis/step03_energy_cycles_audit.txt` (**`PASS_ZERO_EGC_AB_AND_CBS`**) |
| **6.4** | **Inputs** | `output/step03_cycles/*.xml`; Stage 4 verified phenotypes (`109` DOIs) |
| **6.4** | **Script** | `code/stage06/stage06_step04_05_curate_and_verify.py` (`27` targeted curations + `109` strict anaerobic tests) |
| **6.4** | **Outputs** | `output/step06_final_models/` (`18 *.xml`, `SHA256SUMS.txt` `18/18 OK`, `step04_05_curation_log.tsv`, manifest); `output/step04_phenotypes/step04_phenotype_tests_all_18.{tsv,md}`; `analysis/step04_phenotypes_audit.txt` (**`100` PASS / `7` NOTE / `2` GAP; syntroph no-sink `0.00000–0.00003`**) |
| **6.5** | **Inputs** | `output/step06_final_models/` (`11` Archaea; `mba/mcj` `DIET` re-wired to `Fd_ox/Fd_red`, `ΔQ=0`) |
| **6.5** | **Script** | `code/stage06/stage06_step04_05_curate_and_verify.py` (`HiGHS` cross-check on `mfi` neg ctrls) |
| **6.5** | **Outputs** | `output/step05_methanogenesis/step05_ch4_yield_and_guild_11.{tsv,md}`; `analysis/step05_methanogenesis_audit.txt` (**`11/11` PASS; exact `M4=0.250`, `M5=1.000`, `DIET=0.125`; `8/8` ethanol leaks closed**) |
| **6.6** | **Inputs** | `output/step06_final_models/*.xml` (`18`); `output/step01_memote_before/` (`18` baseline HTMLs) |
| **6.6** | **Script** | `code/stage06/stage06_step06_memote_after_and_gate1.py` (5 workers, full suite, Stop-check B evaluator) |
| **6.6** | **Outputs** | `output/step06_memote_after/` (`18` HTMLs + before-vs-after TSV/MD); `analysis/step06_memote_after_audit.txt`; **`analysis/stop_check_B.txt`** (**`18/18` stoich passed, mean `83.58%→83.36%`, EGC `54→9`, GATE 1 `PASS_WITH_DOCUMENTED_NOTES`**) |
| **6.6b** | **Inputs** | `output/step06_final_models/*.xml` (untouched); exact local BiGG MIRIAM (`12,742` mets / `25,643` rxns); Stage 7.1 `swo` butyrate `-0.708` |
| **6.6b** | **Scripts** | `code/stage06/stage06_step06b_polish_all_notes.py` + `code/stage06/stage06_step06b_memote_final.py` |
| **6.6b** | **Outputs** | `output/step06b_polished/` (`18 *.xml`, `SHA256SUMS.txt` `18/18 OK`, **symlinked into Stage 7**); `output/step06b_memote_final/` (**mean `83.58%→88.56%`**, `mac 41.1→86.6%`, `mba 41.8→86.7%`, `swo 84.4→89.0%`, **`0` real EGCs**); `analysis/stop_check_B.txt` |
| **7.1** | **Inputs** | `stages/07_baseline/input/models/` (`18` `step06b_polished/`); `raw-data/stage07_medium_bounds_auxotrophy_50doi.xlsx` (`50` DOIs, SHA-256 `cd9be0bb...`) |
| **7.1** | **Script** | `code/stage07/stage07_steps_01_02_03.py` (basal anoxic medium + organism uptake/GAM/NGAM bounds) |
| **7.1** | **Outputs** | `output/step01_medium/` (`18 *.xml`, `SHA256SUMS.txt` `18/18 OK`, `step01_medium_bounds_18_models.{tsv,md}`, `step01_wb_vs_sbml_audit.tsv`); `analysis/step01_medium_audit.txt` (**`18/18` `μ=0.014–0.106 h⁻¹` PASS**) |
| **7.2** | **Script** | `code/stage07/stage07_steps_01_02_03.py` (`pfba`, `frac=1.0`, GLPK warm-start) |
| **7.2** | **Outputs** | `output/step02_pfba/` (`18` active-flux TSVs, `347–556` rxns/strain, summary TSV/MD); `analysis/step02_pfba_audit.txt` (**`18/18` PASS**) |
| **7.3** | **Script** | `code/stage07/stage07_steps_01_02_03.py` (`FVA 0.95` full-genome + `0.90` key-EX sensitivity; `±999999` clamped in memory) |
| **7.3** | **Outputs** | `output/step03_fva/` (`18` full-genome TSVs + `231` key-EX rows + summary TSV/MD); `analysis/step03_fva_audit.txt` (**PASS**; `7.3b pyTFA/eQuilibrator` queued for `8.4`) |
| **7.4** | **Script** | `code/stage07/stage07_steps_04_05.py` (`18 × 31 = 558` single-metabolite dropouts, `AA=-1.0`, `Vit=-0.1`, `ratio<0.05`) |
| **7.4** | **Outputs** | `output/step04_auxotrophy/` (long TSV, summary TSV, compact matrix MD: **`28` `AUX` calls**); `analysis/step04_auxotrophy_audit.txt` (**PASS**) |
| **7.5** | **Script** | `code/stage07/stage07_steps_04_05.py` (`7` active donors `EA/H₂/DIET` vs `NO_SINK` + mono-ctrl + excluded `ckl` ref) |
| **7.5** | **Outputs** | `output/step05_syntrophy/step05_obligate_syntrophy_flags.{tsv,md}`; `analysis/step05_syntrophy_audit.txt` (**`7/7` strictly sink-dependent PASS**) |
| **7.3b** | **Inputs** | Isolated `eq_env` (`equilibrator-api 0.6.0`, `code/envs/eq_env_from_history.yml`, MD5-verified Zenodo `compounds.sqlite`) |
| **7.3b** | **Script** | `code/stage07/stage07_step03b_equilibrator_dg.py` (`35 °C` & `55 °C`, `pH=7.0`, `I=0.15 M`, `pMg=3.0`, `pH₂=0.1–10000 Pa`) |
| **7.3b** | **Outputs** | `output/step06_deep_solve/step03b_equilibrator_dg_35C_55C.{tsv,md}`; `analysis/step03b_equilibrator_audit.txt` (**`M1` `0.39–8.25 Pa` @ `35 °C`, `1.39–26.65 Pa` @ `55 °C`; PASS**) |
| **7.6** | **Inputs** | `output/step01_medium/*.xml`; Stage 2 `step02_ko_assignment/*.mapper.tsv` |
| **7.6** | **Script** | `code/stage07/stage07_step06_deep_solve.py` (`cycleFreeFlux` w/ per-rxn fallback, KO cross-check, `42`-run `NR` sweep, `mbg`/`gsu` diag) |
| **7.6** | **Outputs** | `output/step06_deep_solve/step06_{loopless_cff_fva_18,aux_ko_crosscheck_28,nr_sensitivity_sweep}.{tsv,md}`, `step06_mbg_and_gsu_diagnostics.md`; `analysis/step06_deep_solve_audit.txt` (**`mth` `31→2`, `9` TRUE_AUX / `21` GAP / `4` B7 masked, `42` sweeps; PASS**) |
| **8.0** | **Script** | `code/stage08/stage08_step00_harmonize.py` (`14` ModelSEED + `4` BiGG → canonical `e0`; clears `gme` `283` stale objs; Stage `7.6` hygiene) |
| **8.0** | **Outputs** | `stages/08_pairs_dg/output/step00_harmonized/` (`18 *.xml`, **`2,166/2,204` (`98.3%`) mapped**); `analysis/step00_harmonization_audit.txt` (**PASS**) |
| **8.1** | **Script** | `code/stage08/stage08_step01_smetana.py` (`smetana 1.2.1` + `SCIP` MILP, `min_g=0.01`, `4` workers) |
| **8.1** | **Outputs** | `output/step01_smetana/step01_smetana_mip_mro_55.{tsv,md}`; `analysis/step01_smetana_audit.txt` (**`55/55 OK`: `OX_METH` `MIP=4.71, MRO=0.224` vs `H2_COMP` `MRO=0.453`; PASS**) |
| **8.2** | **Script** | `code/stage08/stage08_steps_02_03_05_coupling.py` (`110` coupled `1:1` equal-growth `MIET`/`DIET` solves) |
| **8.2** | **Outputs** | `output/step02_coupling/step02_pair_coupling_110.{tsv,md}`; `analysis/step02_coupling_audit.txt` (**`104/110` feasible; `gme+mba` `DIET` `μ=0.0996, e⁻=68.1`, `23.1×` over `MIET`; PASS**) |
| **8.3** | **Outputs** | `output/step03_classification/step03_pair_classification.{tsv,md}`; `analysis/step03_classification_audit.txt` (**`MIET`: `24` strong / `21` weak / `6` infeas; `DIET`: `21` strong / `22` weak / `8` neutral; `4` H₂-comp**) |
| **8.4** | **Script** | `code/stage08/stage08_step04_equilibrator_exchanges.py` (`equilibrator-api 0.6.0`, `35 °C` & `55 °C`, `pH=7`, `[For]=10 µM`) |
| **8.4** | **Outputs** | `output/step04_dg/step04_{exchange_dg,diet_half_reactions}_35C_55C.{tsv,md}`, `step04_formate_window_35C_55C.tsv`; `analysis/step04_dg_audit.txt` (**`26/28` nominal `ΔG′<0`; exact Hess closure**) |
| **8.5** | **Outputs** | `output/step05_decisions/step05_pair_decisions.{tsv,md}`; `analysis/step05_decisions_audit.txt` *(preserved `1:1` snapshot; superseded by `8.6`)* |
| **8.6** | **Scripts** | `code/stage08/stage08_step06_steadycom_and_resolve.py` + `stage08_step06_thermo_vant_hoff.py` |
| **8.6** | **Outputs** | `output/step06_resolved/` (exact `SteadyCom` `99/110`, `e⁻` err `3.55e-15`, **`12` BOTH / `36` MIET-only / `3` NEITHER / `4` CUT**, `35 °C` box `pH₂ 0.39–4.85 Pa` & `[For]≤3.99 µM`, `55 °C` van 't Hoff, `38` BiGG audit); `analysis/step06_{steadycom,thermo}_audit.txt` (**PASS**) |
| **9.1** | **Script** | `code/stage09/stage09_step01_candidates.py` (locks `X_min=0.05`, nominal `67 e⁻` feed, `35/55 °C` operating box) |
| **9.1** | **Outputs** | `stages/09_gate2/output/step01_candidates/` (**`2,645` A-MIET, `7` B-MIET, `423` A-DIET pure, `7` cut, `4/4` PDF ctrls**); `analysis/step01_candidates_audit.txt` (**PASS**) |
| **9.2** | **Script** | `code/stage09/stage09_step02_pycomo_build.py` (`pycomo 0.3.0`, `org{idx}_` fix for `mth`/`mthr`) |
| **9.2** | **Outputs** | `output/step02_community_models/` (**`16/16` `0`-error `SBML L3V1 FBCv2`**: `4` ctrls + `TOP` `MIET`/`DIET` + `TOP2` Pool B); `analysis/step02_pycomo_audit.txt` (**PASS**) |
| **9.3** | **Scripts** | `code/stage09/stage09_community_core.py` + `stage09_step03_tier_a.py` (`3,075` exact `SteadyCom`, `8` cores, `r_M*>0`, `_dgb_from_pcrit()`) |
| **9.3** | **Outputs** | `output/step03_tier_a/` (**`2,538` A-MIET, `398` A-DIET, `7` B-MIET**, `e⁻` err **`4.31e-14`**, **`599` survivors / `core51`**); `analysis/step03_tier_a_audit.txt` (**PASS**) |
| **9.4** | **Script** | `code/stage09/stage09_step04_tier_b.py` (`5` OAT × `7` + `200`-pt LHS, `seed=42`, `DIET>MIET` crossover) |
| **9.4** | **Outputs** | `output/step04_tier_b/` (**`1,575` OAT, `10,200` LHS, mean `S=0.9184`**, `21` crossover curves; `DIET μ*=0.1116` > `MIET 0.0774` @ `≤40 e⁻`); `analysis/step04_tier_b_audit.txt` (**PASS**) |
| **9.5** | **Script** | `code/stage09/stage09_step05_loo.py` (`200` member knockouts across `core51`, `15 s` timeout) |
| **9.5** | **Outputs** | `output/step05_loo/` (**`200` LOO rows, mean `R=0.6383`**, `02155` `MIET` re-check `INFEASIBLE`/stiff); `analysis/step05_loo_audit.txt` (**PASS**) |
| **9.6** | **Script** | `code/stage09/stage09_step06_cci_pareto.py` (`CCI=0.2×5`, `C–G` Pareto front, `20`-weight grid) |
| **9.6** | **Outputs** | `output/step06_cci/` (**`DIET #1` `01536` `0.9094` [`20/20`], `MIET #1` `01147` `0.8688` [`17/20`], `Pool B #1` `00007` `0.8577` [`11/20`], `τ=0.7995`**); `analysis/step06_cci_audit.txt` (**PASS**) |
| **9.7** | **Script** | `code/stage09/stage09_step07_fva_windows.py` (`SteadyCom` `FVA` `X_min–X_max` & `CH₄` @ `0.95/0.90 × μ*`) |
| **9.7** | **Outputs** | `output/step07_fva/` (**`24` consortia, `246` window rows**); `analysis/step07_fva_audit.txt` (**PASS**) |
| **9.8** | **Script** | `code/stage09/stage09_step08_validity_tests.py` (+ `T1b`/`T2b` check) |
| **9.8** | **Outputs** | `output/step08_validity/` + **`analysis/stop_check_C.txt`** (**`T1` strict `0/4 FAIL`, `T2@-0.005` `14/14`, `T3` `7/8 PASS + 1 n=12 tie`, `T4` `τ=0.8003`, `T5` `41/41` → `COMPLETE_WITH_HONEST_T1_CAVEAT`**) |
| **9.9** | **Script** | `code/stage09/stage09_step09_gate2_decision.py` (`5` Gate-2 criteria per member) |
| **9.9** | **Outputs** | `output/step09_gate2/step09_gate2_membership_decision.md` (**`9` consortia, `31` members: `26` KEEP / `5` KEEP_WITH_FLAG / `0` DROP**); `analysis/step09_gate2_audit.txt` (**GATE 2 PASS**) |
| **9.10** | **Script** | `code/stage09/stage09_step10_resolve_all.py` (`GLPK presolve=True` vs `False`, `T2` leak trace & `-0.005`, `T1c`/`T1d`, `T3` exact stats, `CCI_adj`) |
| **9.10** | **Outputs** | `output/step10_resolved/` (**`02155 MIET μ*=0.07390, CH₄=7.4542`; `T2@-0.005 14/14` + `4/4` winners OK; `T1c 2/4 #1`, `T1d 2.01–2.91×`; `T3 7/8 + 1 n=12 tie`; `CCI_adj -0.05`: DIET `01536`, MIET `01532`**); `analysis/step10_resolution_audit.txt` (**COMPLETE_WITH_HONEST_T1_CAVEAT**) |
| **9.11** | **Script** | `code/stage09/stage09_step11_fix_abundances_and_timeouts.py` + upgraded `stage09_community_core.py` (`GLPK presolve=True, timeout=30s`, `classify_lp_solution()`, primal validator; Stage 3 untouched) |
| **9.11** | **Outputs** | `output/step11_repaired/` (**`0` neg X / `0` bound viol; `125/132` TA + `3/6` LOO + `1/11` S8.6 recovered; `7` TA `TIME_LIMIT`; `02154 CCI=0.9097` [`0` SPOF]; FVA split `198/48`**) + `validation_status_matrix.md`, `decision_log.md`, `REPRODUCIBILITY.md`, `STAGE_03_TO_09_SHA256SUMS.txt` (`121` files) |
| **10.1** | **Script/Out** | `code/stage10/stage10_step01_candidates.py` → `stages/10_diet_structure/output/step01_candidates/` (**`132` cands: `101` shortlist `8` DIET + `31` ref `3`; `17` reused Stage 2.5**) |
| **10.2** | **Script/Out** | `code/stage10/stage10_step02_afdb_structures.py` → `output/step02_structures/` (**`96` AFDB PDBs: `86 pLDDT≥70`, `10 <70` skip, `36` pending ColabFold**) |
| **10.3** | **Script/Out** | `code/stage10/stage10_step03_foldseek.py` → `output/step03_foldseek/` (**`16` reused + `61/62` new API, `557` raw hits, `51` high-conf; `1` ref `gsu` `URLError`**) |
| **10.4** | **Script/Out** | `code/stage10/stage10_step04_metrics.py` → `output/step04_metrics/` (**`23` pilins: `3` `4/4` e-pili incl. `gme` `GMET_RS19160` `59 aa, 13.56%`; `71` cyts: `51` `INFERRED` 3D spacings**) |
| **10.5** | **Script/Out** | `code/stage10/stage10_step05_competence_calls.py` → `output/step05_competence/` (**`8/8` shortlist graded: `6 partial, 2 unsupported`; PDF p. 19 cap enforced**); `analysis/stage10_completion_audit.txt` (**COMPLETE_CAPPED_AT_PARTIAL**) |
| **11.1** | **Script/Out** | `code/stage11/stage11_step01_config.py` → `stages/11_dynamics/input/stage11_config.json` & `output/step01_config/` (**`13` runs, `3,200 mgCOD/L`, `AA/Vit=-0.005`, `GLPK presolve=True`**) |
| **11.2** | **Script/Out** | `code/stage11/stage11_step02_gas_liquid.py` → `output/step02_gas_liquid/` (**Sander 2015 `H₂/CH₄/CO₂`, `9/9 Radau` checks, err `1.78e-15`**) |
| **11.3** | **Script/Out** | `code/stage11/stage11_step03_04_dfba_engine.py` → `output/step03_04_dfba/` (**`26/26` `dFBA` LPs, `e_diet` err `3.62e-10`, `ATPM` slack, `26/26` ctrls PASS**) |
| **11.4** | **Script/Out** | Same engine (`Radau` `rtol=1e-7`) → `26` CSVs (`Batch 120 h`, `CSTR 240 h @ D=0.02`; **`00007` CSTR `51.18`, `01147` Batch `38.31`, `01532` `33.77`, `02154` CSTR `20.26` vs `01955` `19.29`**) |
| **11.5** | **Script/Out** | `code/stage11/stage11_step05_scenarios_sensitivity.py` → `output/step05_scenarios/` (**`16` scenarios + `12` OAT; top driver `CSTR_D_h1=52.84%`; `DIET` immune to `+500 Pa H₂` pulse vs `MIET -15.6%`**) |
| **11.6** | **Script/Out** | `code/stage11/stage11_step06_balances_and_notebook.py` → `output/step06_balances/` (**`26/26` exact `COD ≤ 0.0004%`, `C ≤ 0.0003%`**) + `code/stage11/stage11_dfba_walkthrough.ipynb` (**PASS**) *(superseded by `11.7–11.8` non-circular audit!)* |
| **11.7** | **Script/Out** | `code/stage11/stage11_step07_remediated_dfba.py` → `output/step07_remediated/` (**`57` sims, non-circular `COD ≤ 0.0273%` / `std142 ≤ 0.399%`, `C ≤ 0.0065%`, `1.0 atm` vent, `R11` halted @ `8.25 Pa`, `R13b=0.00005`, `109-DOI` `Ks/μ_max`, `dt` conv.**) |
| **11.8** | **Script/Out** | `code/stage11/stage11_step08_independent_validation.py` → `output/step08_independent_validation/` (**`PASS=55, TRACE_AA=2, FAIL=0`; `29/29` CSV; `6/21` FVA; `4/4` executed `.ipynb` v2**); `analysis/step08_independent_validation_audit.txt` (**PASS_ALL_STRICT_CHECKS**) |
| **12.1** | **Script/Out** | `code/stage12/stage12_step01_members_and_roles.py` (`v2`) → `stages/12_spec/output/step01_members_roles/` (**`11` consortia, `M5` fixed & `11/11` cross-asserted vs Stage 9, `01955` flags=`1`, `0/11` `mac+mcj`, `9`-row `02154/01955` Gate-2 addendum, `guild_vs_modules_note`**) |
| **12.2** | **Script/Out** | `code/stage12/stage12_step02_interactions.py` (`v2`) → `output/step02_interactions/` (**`61/61` `C(K,2)` pairs: `37` `OX_METH`, `13` `METH_METH`, `10` `OX_OX`, `1` `H2_COMPETITOR`; `16/21` `μ* ≤40`, `18/21` `NEVER_IN_0_80`; `02155` corrected**) |
| **12.3** | **Script/Out** | `code/stage12/stage12_step03_risk_register.py` (`v2`) → `output/step03_risks/` (**`19` risks: `HIGH=5, MEDIUM=7, LOW=7` — added `R-17` `sfu 4.99%`, `R-18` `6` diff-strain KEGG, `R-19` `METH_METH` + `0.0003` tie; `R-08` clarified `0/11`**) |
| **12.4** | **Script/Out** | `code/stage12/stage12_step04_ranges_envelopes.py` (`v2`) → `output/step04_ranges/` (**`11` envelopes + `14` regime-split rows + `40/40` reconciled member ranges, `0` `-0.0000`, `01532 H₂-pulse` explained**) |
| **12.5** | **Script/Out** | `code/stage12/stage12_step05_evidence_and_spec.py` (`v2`) → `output/step05_specification/PRELIMINARY_IN_SILICO_CONSORTIUM_SPECIFICATION.md` (**`267` UNIQUE tagged rows, `0` dups: `156` Model, `70` Lit, `29` TBC, `12` Design + exact replay cmds**) |
| **12.6** | **Script/Out** | `code/stage12/stage12_step06_falsification_plan.py` (`v2`) → `output/step06_falsification/` (**`7` bench tests + `30`-row Meas. #6 per-member dropouts [`02154 −mac`=`100.0%` vs `R=0.9037`]; #2/#4/#7 clarified**) |
| **12.7** | **Script/Out** | `code/stage12/stage12_step07_vc_and_checksums.py` (`v2`) → `output/step07_vc_package/` + **expanded `analysis/STAGE_00_TO_12_SHA256SUMS.txt` (all non-empty `00–12` scripts, envs, raw manifests, `18` SBMLs, `18` MEMOTE HTMLs, `16` PyCoMo XMLs, `29` CSVs, `pipeline.html`, Stage 12)** + `reproducibility_manifest_v2.json` |
