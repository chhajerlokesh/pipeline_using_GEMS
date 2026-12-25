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

Next stage to append: **Stage 1 (`01_genomes` — resolve 27 genomes)** *(pending)*.
