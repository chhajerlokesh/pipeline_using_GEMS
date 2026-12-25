# Stage 0 — Step 0.5: Marker Sets (`R_m`) for Modules M1–M7

Defines each module's required marker set `R_m` using verified current ECs and KO IDs from Step 0.3 and locked module IDs from Step 0.4. Alternatives from the workbook's `alternative enzyme` column are encoded as `OR` (or `AND` where two enzymes substitute together).

> **Scope note:** This is Step 0.5 only. The verbatim membership rule header is added in **Step 0.6**, and transfer-mode scenario lock is recorded in **Step 0.7**.

## 1. Marker-Set Size Summary (`|R_m|`)

| Module | Required markers (`|R_m|`) | Optional (excluded) | Full carrier (`s = 1`) | Partial carrier (`s >= 0.67`) |
|---|---:|---:|---|---|
| **`M1`** | 5 | 0 | `5/5` | `4/5` |
| **`M2`** | 5 | 0 | `5/5` | `4/5` |
| **`M3`** | 5 | 2 | `5/5` | `4/5` |
| **`M4`** | 8 | 0 | `8/8` | `6/8` |
| **`M5`** | 4 | 0 | `4/4` | `3/4` |
| **`M6a`** | 3 | 0 | `3/3` | `3/3` |
| **`M6b`** | 4 | 0 | `4/4` | `3/4` |
| **`M7`** | 1 | 0 | `1/1` | `1/1` |

## 2. Detailed Marker Sets (`R_m`)

| Module | Marker ID | Role | Logic rule (`OR` / `AND`) | Core EC(s) | Alt EC(s) | Non-EC / Stage 2.3–2.4 note |
|---|---|---|---|---|---|---|
| `M1` | `M1_01` | required | `EC 6.4.1.3 OR EC 2.1.3.1` | `6.4.1.3` | `2.1.3.1` | Workbook Sheet1!A3/I3 alternative; confirm canonical subunits in Stage 2.3 (e.g., K01965/K01966). |
| `M1` | `M1_02` | required | `EC 5.4.99.2` | `5.4.99.2` | `none` | K01847-K01849. |
| `M1` | `M1_03` | required | `EC 6.2.1.5` | `6.2.1.5` | `none` | Confirm sucC/sucD (K01902/K01903) vs GTP-forming pair in Stage 2.3. |
| `M1` | `M1_04` | required | `EC 7.2.4.2 OR (EC 1.1.1.37 AND EC 1.1.1.38)` | `7.2.4.2` | `1.1.1.37;1.1.1.38` | Workbook Sheet1!A6/I6 alternative requires BOTH 1.1.1.37 and 1.1.1.38 to replace 7.2.4.2. |
| `M1` | `M1_05` | required | `EC 1.3.5.1 OR cytoplasmic_fumarate_reductase` | `1.3.5.1` | `none` | Enzyme list §1 line 7; also check K00241/K00242 if assigned in KofamScan. |
| `M2` | `M2_01` | required | `EC 2.8.3.8 OR (EC 2.3.1.8 AND EC 2.7.2.1)` | `2.8.3.8` | `2.3.1.8;2.7.2.1` | Workbook Sheet1!A11/I11 alternative; 2.3.1.8 and 2.7.2.1 are shared with M3 and M5. |
| `M2` | `M2_02` | required | `EC 2.3.1.9` | `2.3.1.9` | `none` | K00626. |
| `M2` | `M2_03` | required | `EC 1.3.8.1 OR EC 1.3.1.109 (subunit KOs: K00248 AND K03521 AND K03522)` | `1.3.8.1` | `1.3.1.109` | Confirm Etf-Bcd operon synteny in Stage 2.3. |
| `M2` | `M2_04` | required | `EC 1.5.5.1 OR EC 1.3.1.109 (subunit KOs: K00248 AND K03521 AND K03522)` | `1.5.5.1` | `1.3.1.109` | EC 1.5.5.1 maps to K00311 in KEGG. |
| `M2` | `M2_05` | required | `etfA AND etfB (K03522 AND K03521)` | `none` | `none` | Workbook Sheet1!A15 mapped alongside 1.3.8.1 or 1.5.5.1. |
| `M3` | `M3_01` | required | `EC 1.1.1.1` | `1.1.1.1` | `none` | Broad EC (11 KOs in KEGG); confirm canonical ethanol ADH subset (e.g., K00001) in Stage 2.3. |
| `M3` | `M3_02` | required | `EC 1.2.7.5 OR EC 1.2.1.3 OR EC 1.2.1.10` | `1.2.7.5` | `1.2.1.3;1.2.1.10` | Workbook Sheet1!A20/I20 alternative; either alternative replaces 1.2.7.5. |
| `M3` | `M3_03` | required | `EC 1.2.7.4 AND EC 2.3.1.169` | `1.2.7.4;2.3.1.169` | `none` | 1.2.7.4 replaces legacy 1.2.99.2 (Step 0.3). Shared with M5; confirm cdhA-E (K00192-K00197) in Stage 2.3. |
| `M3` | `M3_04` | required | `EC 4.2.1.1` | `4.2.1.1` | `none` | Multiple CA classes (8 KOs in KEGG). |
| `M3` | `M3_05` | required | `EC 2.3.1.8 AND EC 2.7.2.1` | `2.3.1.8;2.7.2.1` | `none` | Shared with M2 (alt) and M5 (alt); MetaCyc confirmed 2.7.2.1 in META:ACETATEKIN-RXN. |
| `M3` | `M3_OPT_01` | optional_not_in_Rm | `EC 3.5.4.25 (OPTIONAL; excluded from |R_M3|)` | `none` | `3.5.4.25` | Workbook row 23; marked optional in PDF Stage 0 table (p. 4). |
| `M3` | `M3_OPT_02` | optional_not_in_Rm | `EC 2.5.1.9 (OPTIONAL; excluded from |R_M3|)` | `none` | `2.5.1.9` | Workbook rows 24-25 (merged duplicate); marked optional in PDF Stage 0 table (p. 4). |
| `M4` | `M4_01` | required | `EC 1.2.7.12` | `1.2.7.12` | `none` | 1.2.7.12 replaces legacy 1.2.99.5 (Step 0.3); K00200-K00203, K11261. |
| `M4` | `M4_02` | required | `EC 2.3.1.101` | `2.3.1.101` | `none` | K00672. |
| `M4` | `M4_03` | required | `EC 3.5.4.27` | `3.5.4.27` | `none` | K01499. |
| `M4` | `M4_04` | required | `EC 1.5.98.1` | `1.5.98.1` | `none` | K00319. |
| `M4` | `M4_05` | required | `EC 1.5.98.2` | `1.5.98.2` | `none` | K00320. |
| `M4` | `M4_06` | required | `EC 2.8.4.1` | `2.8.4.1` | `none` | K00399/K00401/K00402; shared with M5. |
| `M4` | `M4_07` | required | `EC 7.2.1.4` | `7.2.1.4` | `none` | PDF † addition; K00577-K00584; shared with M5. |
| `M4` | `M4_08` | required | `EC 1.8.98.1 (OR soluble hdrABC K03388-K03390 — confirm in Stage 2.3)` | `1.8.98.1` | `none` | Important archaeal variant check (Methanosarcina vs hydrogenotrophic orders). |
| `M5` | `M5_01` | required | `(EC 2.7.2.1 AND EC 2.3.1.8) OR EC 6.2.1.1` | `2.7.2.1;2.3.1.8` | `6.2.1.1` | Methanosarcina uses ack/pta; Methanothrix (mcj) uses acs (PDF pp. 4, 8). |
| `M5` | `M5_02` | required | `EC 1.2.7.4 AND EC 2.3.1.169` | `1.2.7.4;2.3.1.169` | `none` | 1.2.7.4 replaces legacy 1.2.99.2 (Step 0.3); shared with M3; confirm K00192-K00197 in Stage 2.3. |
| `M5` | `M5_03` | required | `EC 2.8.4.1` | `2.8.4.1` | `none` | K00399/K00401/K00402; shared with M4. |
| `M5` | `M5_04` | required | `EC 7.2.1.4` | `7.2.1.4` | `none` | PDF † addition; K00577-K00584; shared with M4. |
| `M6a` | `M6a_01` | required | `EC 1.12.7.2 OR EC 1.12.1.3 OR EC 1.12.98.1 OR Hox/Ech/Ehb` | `1.12.7.2` | `1.12.1.3;1.12.98.1` | PDF p. 8 also lists uptake hydrogenase KOs K06281/K06282/K00436 — confirm in Stage 2.3. |
| `M6a` | `M6a_02` | required | `EC 1.17.1.10 OR EC 1.17.1.9 OR FDH_subfamily` | `1.17.1.10` | `1.17.1.9` | 1.17.1.9 fixes workbook typo 1.17.19 AND absorbs legacy 1.2.1.2 (Step 0.3). |
| `M6a` | `M6a_03` | required | `(EC 1.17.1.9 OR EC 1.17.1.10) AND (EC 1.12.7.2 OR EC 1.12.1.3 OR EC 1.12.98.1)` | `1.17.1.9;1.17.1.10;1.12.7.2;1.12.1.3;1.12.98.1` | `none` | Functional pair matching PDF Stage 0 table p. 4 ('fdh + hydrogenase'). |
| `M6b` | `M6b_01` | required | `EC 7.2.1.2` | `7.2.1.2` | `none` | KEGG EC returns K03614-K03616; confirm full complex K03612-K03617 (PDF p. 8) in Stage 2.3. |
| `M6b` | `M6b_02` | required | `EC 7.1.1.8 OR EC 7.1.1.2 OR cytochrome_b_quinone_oxidoreductase` | `7.1.1.8` | `7.1.1.2` | 7.1.1.8 replaces legacy 1.10.2.2 (Step 0.3). Note 7.1.1.2 is widespread (48 KOs) — necessary, not sufficient (PDF p. 8). |
| `M6b` | `M6b_03` | required | `EC 1.18.1.3` | `1.18.1.3` | `none` | 10 KOs in KEGG; confirm relevant electron-transfer subunit in Stage 2.3. |
| `M6b` | `M6b_04` | required | `multiheme_c_type_cytochromes OR PilA_e_pili OR outer_surface_cytochromes OR FeS_oxidoreductase` | `none` | `none` | PDF p. 8 caveat: generic Rnf/quinone/cytochromes are necessary, NOT sufficient for DIET. |
| `M7` | `M7_01` | required | `EC 2.3.1.184` | `2.3.1.184` | `none` | K13060 plus related AHL synthase KOs (11 KOs total in KEGG). |

## 3. Notable Step 0.5 Curations (from Step 0.3 live verification)

- **Excluded mislabeled EC:** `1.2.99.6` is **not** in any marker set (confirmed aldehyde/carboxylate reductase in KEGG & MetaCyc 30.1). Formate hydrogenlyase (`M6a_03`) is encoded as `fdh + hydrogenase`.
- **Optional enzymes excluded from `|R_M3|`:** `3.5.4.25` (`M3_OPT_01`) and `2.5.1.9` (`M3_OPT_02`).
- **0-KO active EC handled cleanly:** `1.3.1.109` (bifurcating Etf-Bcd) is retained as an `OR` alternative in `M2_03`/`M2_04`, flagged for subunit KO scoring (`K00248 + K03521 + K03522`).
- **Subtle KEGG KO discrepancy flagged for Stage 2.3:** EC `1.8.98.1` maps to `HdrDE` (`K08264/K08265`) in KEGG, whereas the PDF starting marker table also lists soluble `HdrABC` (`K03388-K03390`). Both should be checked in Stage 2.3.
- **M6b caveat:** Generic ECs (`Rnf`, quinone/cytochrome oxidoreductase, `1.18.1.3`) are necessary, **not** sufficient for DIET; `M6b_04` requires the Stage 2.4 CxxCH/PilA/outer-surface cytochrome screen.
