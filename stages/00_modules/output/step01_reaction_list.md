# Stage 0 — Step 0.1: Reaction & Enzyme Inventory

Source files read verbatim (no EC edits or stoichiometry balancing applied yet — those belong to Steps 0.2–0.3):
- `stages/00_modules/raw-data/Enzyme list.txt` (49 enzyme entries across 6 sections)
- `stages/00_modules/raw-data/heat map 12.12.25.xlsx` (`Sheet1`, 40 enzyme entries including alternative-enzyme columns `I:J`; `Sheet2` and `Sheet3` are empty)

> **Note:** Workbook strain color-coding and `Theoretical percentage %` rows are excluded per DIET-SynCom pipeline v3 rules.

## 1. Reaction Chain Overview (Substrate -> CH4 + CO2)

| Reaction step | Provisional module | Conversion (unbalanced; balanced in Step 0.2) | Source coverage |
|---|---|---|---|
| Propionate oxidation | M1 (provisional) | Propionate -> acetate + HCO3- + H+ + H2 (or e-) | Enzyme list §1; Workbook rows 3–7 |
| Butyrate oxidation | M2 (provisional) | Butyrate -> 2 acetate + H+ + H2 (or e-) | Enzyme list §2; Workbook rows 11–15 |
| Ethanol oxidation | M3 (provisional) | Ethanol -> acetate + H+ + H2 (or e-) | Enzyme list §3; Workbook rows 19–20 |
| Acetate oxidation (SAO) | M3 (provisional) | Acetate -> 2 HCO3- + H+ + H2 (or e-) | Enzyme list §3; Workbook rows 21–22 |
| Mediated transfer (MIET) | M6a (provisional) | Formate <-> H2 + HCO3- (H2/formate shuttles) | Enzyme list §4; Workbook rows 34–39 |
| Direct transfer (DIET) | M6b (provisional) | Donor e- export -> methanogen e- uptake (half-reactions) | Enzyme list §5; Workbook rows 43–46 |
| Hydrogenotrophic methanogenesis | M4 (provisional) | H2/formate + HCO3- + H+ -> CH4 + H2O | Enzyme list §6; Workbook rows 50–55 |
| Acetoclastic methanogenesis | M5 (provisional) | Acetate + H2O -> CH4 + HCO3- (note: not a separate section in Enzyme list.txt; enzymes split across §3 and §6) | Stage 0 table; verify in Steps 0.2–0.4 |
| Quorum-sensing signalling | M7 (provisional) | AHL autoinducer synthesis (regulatory, non-flux) | Workbook only (rows 29–30); absent from Enzyme list.txt |

## 2. Enzymes Listed in `Enzyme list.txt` (Sections 1–6)

### Section 1: Enzymes Involved in Propionate Oxidation (M1 (provisional))

| Line | Subgroup | Enzyme | EC (raw) | Role | Flags |
|---|---|---|---|---|---|
| line 2 | - | Propionyl-CoA carboxylase | `6.4.1.3` | core_listed | - |
| line 3 | - | Methylmalonyl-CoA mutase | `5.4.99.2` | core_listed | - |
| line 4 | - | Succinyl-CoA synthetase (also known as Succinyl-CoA synthase) | `6.2.1.5` | core_listed | - |
| line 5 | - | Oxaloacetate decarboxylase | `7.2.4.2` | core_listed | - |
| line 6 | - | Succinate dehydrogenase | `1.3.5.1` | core_listed | - |
| line 7 | - | Fumarate reductase (Cytoplasmic) | `*(none)*` | no_ec_or_complex | no_ec_listed;needs_specific_ec_or_ko_in_step03 |
| line 8 | - | Methylmalonyl-CoA carboxyltransferase | `2.1.3.1` | alternative | - |
| line 9 | - | Malate dehydrogenase | `1.1.1.37` | alternative | - |
| line 10 | - | Malic enzyme | `1.1.1.38` | alternative | - |

### Section 2: Enzymes Involved in Butyrate Oxidation (M2 (provisional))

| Line | Subgroup | Enzyme | EC (raw) | Role | Flags |
|---|---|---|---|---|---|
| line 12 | - | Acetyl CoA-transferase (HS-CoA transferase) | `2.8.3.8` | core_listed | - |
| line 13 | - | Acetyl-CoA C-acetyltransferase (Thiolase) | `2.3.1.9` | core_listed | - |
| line 14 | - | Butyryl-CoA dehydrogenase | `1.3.8.1` | core_listed | - |
| line 15 | - | Butyryl-CoA dehydrogenase / EtfAB complex (Bifurcating) | `1.3.1.109` | alternative | complex_or_protein_family |
| line 16 | - | Electron-transferring flavoprotein dehydrogenase (ETF-quinone oxidoreductase) | `1.5.5.1` | core_listed | - |
| line 17 | - | Electron-Transferring Flavoproteins (EtfA, EtfB carrier proteins) | `*(none)*` | no_ec_or_complex | no_ec_listed;complex_or_protein_family |

### Section 3: Enzymes Involved in Ethanol and Acetate Oxidation (M3 (provisional))

| Line | Subgroup | Enzyme | EC (raw) | Role | Flags |
|---|---|---|---|---|---|
| line 19 | - | Alcohol dehydrogenase (also referred to as Ethanol dehydrogenase) | `1.1.1.1` | core_listed | - |
| line 20 | - | Aldehyde ferredoxin oxidoreductase | `1.2.7.5` | core_listed | - |
| line 21 | - | Aldehyde Dehydrogenase (NAD+) | `1.2.1.3` | alternative | - |
| line 22 | - | CoA-acetylating Aldehyde Dehydrogenase | `1.2.1.10` | alternative | - |
| line 23 | - | CO Dehydrogenase/Acetyl-CoA Synthase (CODH/ACS) (Wood–Ljungdahl pathway enzyme) | `1.2.99.2 / 2.3.1.169` | core_listed | multi_ec_entry |
| line 24 | - | Acetate decarboxylation enzymes | `*(none)*` | no_ec_or_complex | no_ec_listed;needs_specific_ec_or_ko_in_step03 |
| line 25 | - | Carbonic anhydrase | `4.2.1.1` | core_listed | - |
| line 26 | - | Phosphotransacetylase | `2.3.1.8` | core_listed | - |
| line 27 | - | Acetate kinase | `2.7.2.1` | core_listed | - |

### Section 4: Enzymes for Mediated Interspecies Electron Transfer (MIET) (M6a (provisional))

| Line | Subgroup | Enzyme | EC (raw) | Role | Flags |
|---|---|---|---|---|---|
| line 30 | Hydrogenases | Ferrodoxin hydrogenase ([FeFe]/[NiFe]) | `1.12.7.2` | core_listed | - |
| line 31 | Hydrogenases | Hydrogen dehydrogenase (NAD+) (Hnd) | `1.12.1.3` | core_listed | - |
| line 32 | Hydrogenases | Coenzyme F420 hydrogenase | `1.12.98.1` | core_listed | - |
| line 33 | Hydrogenases | Formate hydrogenlyase | `1.2.1.2 + 1.2.99.6` | core_listed | multi_ec_entry |
| line 34 | Hydrogenases | Hox (Hydrogenase involved in confurcation) | `*(none)*` | no_ec_or_complex | no_ec_listed;complex_or_protein_family |
| line 35 | Hydrogenases | Ech (Energy-converting hydrogenase) | `*(none)*` | no_ec_or_complex | no_ec_listed;complex_or_protein_family |
| line 36 | Hydrogenases | Ehb (Energy-converting hydrogenase B) | `*(none)*` | no_ec_or_complex | no_ec_listed;complex_or_protein_family |
| line 38 | Formate Dehydrogenases | Formate dehydrogenase | `1.17.1.10` | core_listed | - |
| line 39 | Formate Dehydrogenases | Formate dehydrogenase - N | `1.17.1.9` | core_listed | - |
| line 40 | Formate Dehydrogenases | Periplasmic Formate Dehydrogenase | `*(none)*` | no_ec_or_complex | no_ec_listed;needs_specific_ec_or_ko_in_step03 |
| line 41 | Formate Dehydrogenases | Membrane-bound, quinone-linked Formate Dehydrogenase | `*(none)*` | no_ec_or_complex | no_ec_listed;needs_specific_ec_or_ko_in_step03 |
| line 42 | Formate Dehydrogenases | FDH1 | `*(none)*` | no_ec_or_complex | no_ec_listed;needs_specific_ec_or_ko_in_step03 |

### Section 5: Enzymes for Direct Interspecies Electron Transfer (DIET) & Electron Transport (M6b (provisional))

| Line | Subgroup | Enzyme | EC (raw) | Role | Flags |
|---|---|---|---|---|---|
| line 44 | - | Rnf Complex (Ferrodoxin:NAD+ oxidoreductase) | `7.2.1.2` | core_listed | - |
| line 45 | - | Ubiquinol-cytochrome C reductase | `1.10.2.2` | core_listed | complex_or_protein_family |
| line 46 | - | NADH-quinone oxidoreductase | `7.1.1.2` | core_listed | - |
| line 47 | - | Ferrodoxin - NAD+ reductase | `1.18.1.3` | core_listed | - |
| line 48 | - | c-type Cytochromes (Cyt-C) | `*(none)*` | no_ec_or_complex | no_ec_listed;complex_or_protein_family |
| line 49 | - | Cytochrome b:quinone oxidoreductase | `*(none)*` | no_ec_or_complex | no_ec_listed;complex_or_protein_family |
| line 50 | - | Iron-sulfur oxidoreductase | `*(none)*` | no_ec_or_complex | no_ec_listed |

### Section 6: Enzymes Involved in Methanogenesis (M4 (provisional))

| Line | Subgroup | Enzyme | EC (raw) | Role | Flags |
|---|---|---|---|---|---|
| line 52 | - | Formylmethanofuran dehydrogenase | `1.2.99.5` | core_listed | - |
| line 53 | - | Formylmethanofuran-tetrahydromethanopterin N-formyltransferase | `2.3.1.101` | core_listed | - |
| line 54 | - | Methenyltetrahydromethanopterin cyclohydrolase | `3.5.4.27` | core_listed | - |
| line 55 | - | Methylene-H4MPT-dehydrogenase | `1.5.98.1` | core_listed | - |
| line 56 | - | Coenzyme F420-dependent methylene-H4MPT reductase | `1.5.98.2` | core_listed | - |
| line 57 | - | Methyl-CoM reductase | `2.8.4.1` | core_listed | - |

## 3. Enzymes Listed in `heat map 12.12.25.xlsx` (`Sheet1`)

### Propionate oxidiser (M1 (provisional))

| Cell | Enzyme | EC (raw) | Role | Workbook pathway | Alternative to | Flags |
|---|---|---|---|---|---|---|
| Sheet1!A3:C3 | Propionyl- Co-A Carboxylase | `6.4.1.3` | core_listed | Propanoate Metabolism | - | - |
| Sheet1!I3:J3 | Methylmalonyl- CoA carboxyltransferase | `2.1.3.1` | alternative | Propanoate Metabolism | Propionyl- Co-A Carboxylase (6.4.1.3) | - |
| Sheet1!A4:C4 | Methylmalonyl- CoA mutase | `5.4.99.2` | core_listed | Propanoate Metabolism | - | - |
| Sheet1!A5:C5 | Succinyl - CoA Synthetase | `6.2.1.5` | core_listed | propanoate Metabolism/Citrate cycle | - | - |
| Sheet1!A6:C6 | Oxaloacetate decarboxylase | `7.2.4.2` | core_listed | Pyruvate Metabolism | - | - |
| Sheet1!I6:J6 | Malate Dehydrogenase + Malic Enzyme | `1.1.1.37 +1.1.1.38` | alternative | Pyruvate Metabolism | Oxaloacetate decarboxylase (7.2.4.2) | multi_ec_alternative |
| Sheet1!A7:C7 | Succinate dehydrogenase | `1.3.5.1` | core_listed | Citrate cycle | - | - |

### Butyrate Oxidiser (M2 (provisional))

| Cell | Enzyme | EC (raw) | Role | Workbook pathway | Alternative to | Flags |
|---|---|---|---|---|---|---|
| Sheet1!A11:C11 | Acetyl CoA- transferase ( HS-CoA transferase) | `2.8.3.8` | core_listed | Butanoate Metabolism | - | - |
| Sheet1!I11:J11 | Phosphotransacetylase / Acetate Kinase | `2.3.1.8 /2.7.2.1` | alternative | Butanoate Metabolism | Acetyl CoA- transferase ( HS-CoA transferase) (2.8.3.8) | multi_ec_alternative |
| Sheet1!A12:C12 | Acetyl - CoA C - acetyltransferase (Thiolase) | `2.3.1.9` | core_listed | FA degradation/ Butanoate Metabolism | - | - |
| Sheet1!A13:C13 | Butyrl - CoA dehydrogenase | `1.3.8.1` | core_listed | FA degradation/ Butanoate Metabolism | - | - |
| Sheet1!A14:C14 | Electron - transferring flavoprotein dehydrogenase( etf - quinone oxidoreductase) | `1.5.5.1` | core_listed | Oxidative phosphorylation | - | - |
| Sheet1!I14:J14 | Butyryl-CoA dehydrogenase / EtfAB complex (Bifurcating) | `1.3.1.109` | alternative | Oxidative phosphorylation | Electron - transferring flavoprotein dehydrogenase( etf - quinone oxidoreductase) (1.5.5.1) | - |
| Sheet1!A15:C15 | etfA/etfB | `Complex` | no_ec_or_complex | Carrier protein, mapped alongside 1.3.8.1 or 1.5.5.1 | - | complex_or_protein_family |

### Ethanol/Acetate Oxidation (M3 (provisional))

| Cell | Enzyme | EC (raw) | Role | Workbook pathway | Alternative to | Flags |
|---|---|---|---|---|---|---|
| Sheet1!A19:C19 | Alcohol dehydrogenase | `1.1.1.1` | core_listed | Glycolysis/Glucneogenesis | - | - |
| Sheet1!A20:C20 | Aldehyde ferrodoxin oxidoreductase | `1.2.7.5` | core_listed | Gycolysis/ Pyruvate Metabolism | - | - |
| Sheet1!I20:J20 | Aldehyde Dehydrogenase (NAD+) or CoA-acetylating | `1.2.1.3 / 1.2.1.10` | alternative | Gycolysis/ Pyruvate Metabolism | Aldehyde ferrodoxin oxidoreductase (1.2.7.5) | multi_ec_alternative |
| Sheet1!A21:C21 | CO Dehydrogenase/Acetyl- CoA Synthase(CODH/ACS) | `1.2.99.2/ 2.3.1.169` | core_listed | Carbon fixation in prokaryotes | - | multi_ec_entry |
| Sheet1!A22:C22 | Carbonic anhydrase | `4.2.1.1` | core_listed | Nitrogen Metabolism/ Carbon Metabolism | - | - |
| Sheet1!A23:C23 | GTP cyclohydrolase 2 | `3.5.4.25` | core_listed | Riboflavin Metabolism | - | non_core_riboflavin_enzyme_in_M3 |
| Sheet1!A24:C24 | Riboflavin synthase subunit alpha | `2.5.1.9` | core_listed | Riboflavin Metabolism | - | non_core_riboflavin_enzyme_in_M3;duplicate_ec_in_workbook_section |
| Sheet1!A25:C25 | Riboflavin synthase | `2.5.1.9` | core_listed | Riboflavin Metabolism | - | non_core_riboflavin_enzyme_in_M3;duplicate_ec_in_workbook_section |

### Quorum sensing molecule (M7 (provisional))

| Cell | Enzyme | EC (raw) | Role | Workbook pathway | Alternative to | Flags |
|---|---|---|---|---|---|---|
| Sheet1!A29:C29 | Autoinducer synthase | `2.3.1.184` | core_listed | Quorum Sensing | - | duplicate_ec_in_workbook_section |
| Sheet1!A30:C30 | Acyl- homoserine lactone synthase | `2.3.1.184` | core_listed | Quorum Sensing | - | duplicate_ec_in_workbook_section |

### Mediated interspecies electron transfer (M6a (provisional))

| Cell | Enzyme | EC (raw) | Role | Workbook pathway | Alternative to | Flags |
|---|---|---|---|---|---|---|
| Sheet1!A34:C34 | Ferrodoxin hydrogenase ( [FeFe]/[NiFe]) | `1.12.7.2` | core_listed | Methane metabolism | - | - |
| Sheet1!A35:C35 | Hydrogen dehydrogenase ( NAD+ ) (Hnd) | `1.12.1.3` | core_listed | Methane metabolism | - | - |
| Sheet1!A36:C36 | Coenzyme F420 hydrogenase | `1.12.98.1` | core_listed | Methane metabolism | - | - |
| Sheet1!A37:C37 | Formate dehydrogenase | `1.17.1.10` | core_listed | Methane metabolism | - | - |
| Sheet1!A38:C38 | Formate dehydrogenase - N | `1.17.19` | core_listed | Nitrogen Metabolism | - | malformed_ec_typo_check |
| Sheet1!A39:C39 | Formate hydrogenlyase | `1.2.1.2 + 1.2.99.6` | core_listed | Microbial metabolism in diverse environment | - | multi_ec_entry |

### Direct Interspecies Electron Transfer (M6b (provisional))

| Cell | Enzyme | EC (raw) | Role | Workbook pathway | Alternative to | Flags |
|---|---|---|---|---|---|---|
| Sheet1!A43:C43 | Rnf Complex | `7.2.1.2` | core_listed | Oxidative phosphorylation/ Nicotinate Metabolism | - | - |
| Sheet1!A44:C44 | Ubiquinol- ccytochrome C reductase | `1.10.2.2` | core_listed | Oxidative Phosphorylation | - | - |
| Sheet1!A45:C45 | NADH- quinone oxidoreductase | `7.1.1.2` | core_listed | Oxidative Phosphorylation | - | - |
| Sheet1!A46:C46 | Ferrodoxin - NAD + reductase | `1.18.1.3` | core_listed | C- fixation Pathway | - | - |

### Methanogenesis (M4 (provisional))

| Cell | Enzyme | EC (raw) | Role | Workbook pathway | Alternative to | Flags |
|---|---|---|---|---|---|---|
| Sheet1!A50:C50 | Formylmethanofuran dehydrogenase | `1.2.99.5` | core_listed | Methane metabolism | - | - |
| Sheet1!A51:C51 | Formylmethanofuran - tetra - hydromethanopterin N - formyltransferase | `2.3.1.101` | core_listed | Methane metabolism | - | - |
| Sheet1!A52:C52 | Methenyltetrahydromethanopterin cyclohydrolase | `3.5.4.27` | core_listed | Methane metabolism | - | - |
| Sheet1!A53:C53 | Methylene - H4MPT - dehydrogenase | `1.5.98.1` | core_listed | Methane metabolism | - | - |
| Sheet1!A54:C54 | Coenzyme F420 - dependent methylene - H4MPT reductase | `1.5.98.2` | core_listed | Methane metabolism | - | - |
| Sheet1!A55:C55 | Methyl - CoM reductase | `2.8.4.1` | core_listed | Methane metabolism | - | - |

## 4. Discrepancies & Issues Flagged for Steps 0.2–0.4

- **EC tokens only in `Enzyme list.txt`** (1): `1.17.1.9`
- **EC tokens only in workbook** (4): `1.17.19`, `2.3.1.184`, `2.5.1.9`, `3.5.4.25`
- **Skipped workbook summary rows** (7): row 8 (Propionate oxidiser): Theoretical percentage %; row 16 (Butyrate Oxidiser): Theoretical percentage %; row 26 (Ethanol/Acetate Oxidation): Theoretical percentage %; row 31 (Quorum sensing molecule): Theoretical percentage %; row 40 (Mediated interspecies electron transfer): Theoretical percentage %; row 47 (Direct Interspecies Electron Transfer): Theoretical percentage %; row 56 (Methanogenesis): Theoretical percentage %
- Duplicate EC `2.5.1.9` in workbook section 'Ethanol/Acetate Oxidation': Riboflavin synthase subunit alpha [Sheet1!A24:C24] vs Riboflavin synthase [Sheet1!A25:C25]
- Duplicate EC `2.3.1.184` in workbook section 'Quorum sensing molecule': Autoinducer synthase [Sheet1!A29:C29] vs Acyl- homoserine lactone synthase [Sheet1!A30:C30]
- **Entries without EC numbers** (must be resolved to KO/EC or flagged for Stage 2.4 / 3.6 HMM/motif scans in Step 0.3): 12 in `Enzyme list.txt`, 1 in workbook.
- **Acetoclastic methanogenesis (M5) gap in `Enzyme list.txt`**: not separated as its own section; acetate activation (`2.7.2.1`, `2.3.1.8`) sits in §3 and `2.8.4.1` sits in §6 (and `6.2.1.1`, `7.2.1.4`, `1.8.98.1` are additions noted in the Stage 0 table for Step 0.3–0.4).
- **Quorum-sensing signalling (M7)**: present in workbook (`2.3.1.184`, rows 29–30) but absent from `Enzyme list.txt`.
- **Riboflavin biosynthesis rows in workbook Ethanol/Acetate Oxidation (`M3`)**: `3.5.4.25` (row 23) and duplicate `2.5.1.9` (rows 24–25) — marked optional in the PDF.
- **Alternative-enzyme placement difference**: workbook places `2.3.1.8 / 2.7.2.1` as an alternative to `2.8.3.8` in Butyrate Oxidation (`M2`), whereas `Enzyme list.txt` lists them under §3 (Ethanol and Acetate Oxidation).
- **Known candidate typo**: workbook row 38 lists `1.17.19` for Formate dehydrogenase - N vs `1.17.1.9` in `Enzyme list.txt` line 37 (to confirm and fix in Step 0.3).
- **Legacy/transferred ECs to verify via KEGG/MetaCyc in Step 0.3**: e.g., `1.2.99.2`, `1.2.99.5`, `1.2.99.6`, `1.2.1.2`.
