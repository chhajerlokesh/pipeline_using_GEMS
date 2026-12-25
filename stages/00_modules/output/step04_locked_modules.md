# Stage 0 — Step 0.4: Locked Module Registry (M1–M7)

Fixed, immutable module IDs reused across **Stages 2, 4, 8, 9, 10, and 12** (combining Step 0.2 balanced equations and Step 0.3 KEGG + MetaCyc 30.1 verified current ECs/KOs).

> **Scope note:** This is Step 0.4 only. Exact required/alternative marker sets `R_m` (`AND`/`OR` logic) are finalized in **Step 0.5**; the verbatim membership rule header is added in **Step 0.6**; transfer-mode lock is recorded in **Step 0.7**.

| Module ID | Name | Type | Reactions | Balanced equation(s) | Verified current ECs | Optional ECs | Non-EC items (later steps) |
|---|---|---|---|---|---|---|---|
| **`M1`** | Propionate oxidation | catabolic_flux | `R01_M1_propionate_ox` | `CH3CH2COO- + 3 H2O -> CH3COO- + HCO3- + H+ + 3 H2` | `6.4.1.3;2.1.3.1;5.4.99.2;6.2.1.5;7.2.4.2;1.1.1.37;1.1.1.38;1.3.5.1` | `none` | cytoplasmic fumarate reductase (Stage 2.3/2.4) |
| **`M2`** | Butyrate oxidation | catabolic_flux | `R02_M2_butyrate_ox` | `CH3CH2CH2COO- + 2 H2O -> 2 CH3COO- + H+ + 2 H2` | `2.8.3.8;2.3.1.8;2.7.2.1;2.3.1.9;1.3.8.1;1.3.1.109;1.5.5.1` | `none` | etfA/etfB carrier complex (map to K03522/K03521 in Step 0.5/Stage 2.3) |
| **`M3`** | Ethanol and acetate oxidation | catabolic_flux | `R03_M3_ethanol_ox;R04_M3_acetate_ox` | `CH3CH2OH + H2O -> CH3COO- + H+ + 2 H2 | CH3COO- + 4 H2O -> 2 HCO3- + H+ + 4 H2` | `1.1.1.1;1.2.7.5;1.2.1.3;1.2.1.10;1.2.7.4;2.3.1.169;4.2.1.1;2.3.1.8;2.7.2.1` | `3.5.4.25;2.5.1.9` | none |
| **`M4`** | Hydrogenotrophic methanogenesis | catabolic_flux | `R05_M4_hydrogenotrophic_methanogenesis` | `4 H2 + HCO3- + H+ -> CH4 + 3 H2O` | `1.2.7.12;2.3.1.101;3.5.4.27;1.5.98.1;1.5.98.2;2.8.4.1;7.2.1.4;1.8.98.1` | `none` | none |
| **`M5`** | Acetoclastic methanogenesis | catabolic_flux | `R06_M5_acetoclastic_methanogenesis` | `CH3COO- + H2O -> CH4 + HCO3-` | `2.7.2.1;2.3.1.8;6.2.1.1;1.2.7.4;2.3.1.169;2.8.4.1;7.2.1.4` | `none` | generic raw label 'Acetate decarboxylation enzymes' consolidated here |
| **`M6a`** | Mediated electron transfer (MIET, formate <-> H2) | electron_transfer | `R07_M6a_formate_h2_transfer` | `HCOO- + H2O -> HCO3- + H2` | `1.12.7.2;1.12.1.3;1.12.98.1;1.17.1.10;1.17.1.9` | `none` | formate hydrogenlyase (fdh + hydrogenase); Hox; Ech; Ehb; periplasmic FDH; membrane-bound quinone-linked FDH; FDH1 |
| **`M6b`** | Direct electron transfer (DIET) | electron_transfer | `R08_M6b_DIET_donor_half;R09_M6b_DIET_acceptor_half;R10_M6b_DIET_net` | `CH3CH2OH + H2O -> CH3COO- + 5 H+ + 4 e- | HCO3- + 9 H+ + 8 e- -> CH4 + 3 H2O | 2 CH3CH2OH + HCO3- -> 2 CH3COO- + H+ + CH4 + H2O` | `7.2.1.2;7.1.1.8;7.1.1.2;1.18.1.3` | `none` | c-type cytochromes (CxxCH); cytochrome b:quinone oxidoreductase; iron-sulfur oxidoreductase; PilA/e-pili & outer-surface cytochromes (added in Stage 2.4) |
| **`M7`** | Quorum-sensing signalling | regulatory_non_flux | `R11_M7_quorum_sensing` | `n/a (regulatory, not a stoichiometric flux reaction)` | `2.3.1.184` | `none` | LuxR-type receptors & signal-degrading enzymes (added in Stage 3.6) |

## Excluded Mislabeled EC

- **`1.2.99.6`** — Confirmed by both KEGG and MetaCyc 30.1 to be aldehyde/carboxylate reductase (0 KOs in KEGG), not formate hydrogenlyase.

## Shared Enzymes Across Multiple Modules

Expected under the many-to-many design (e.g., acetate activation and Wood–Ljungdahl / methanogenesis enzymes appear in more than one module):

- **`1.2.7.4`** → M3, M5
- **`2.3.1.169`** → M3, M5
- **`2.3.1.8`** → M2, M3, M5
- **`2.7.2.1`** → M2, M3, M5
- **`2.8.4.1`** → M4, M5
- **`7.2.1.4`** → M4, M5
