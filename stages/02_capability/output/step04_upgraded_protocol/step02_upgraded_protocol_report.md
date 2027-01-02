# Stage 2 — Upgraded 6-Step Hypothetical DIET Motif Verification Report

- **Generated (UTC):** `2026-12-31T13:51:31Z`
- **Protocol implemented:** *Stage 2 Verification Protocol: Triaging and Validating Hypothetical DIET Motif Proteins* (29 Dec 2026).
- **Feasibility adaptation (transparent):** Replaced licensed/web-gated `SignalP 6.0`, `DeepTMHMM`, `PSORTb 3.0`, and `InterProScan` CLI with **free official UniProt REST API** (`SignalP`-predicted `ft_signal`, `ft_transmem`, `cc_subcellular_location`, `Pfam`, `InterPro`) + **Kyte-Doolittle biophysical fallback** (clearly tagged `BIOPHYS_FALLBACK`), reused cached **Step 2.5–2.6 AFDB + Foldseek `.m8`** (noting Foldseek web API omits `TM-score`; `prob`, `eval ≤ 1e-5`, and `qcov ≥ 70%` enforced explicitly), and left GPU-only `ColabFold` as pending.
- **Zero silent overwrites:** Original Step 2.4–2.8 outputs remain completely untouched.

## 1. Funnel Summary (`27` Genomes)

| Protocol Step | Result |
|---|---|
| **Step 1 — Strict Motif Pre-Filter** | **`757`** hypothetical candidates (`multiheme≥4=14`, `e-pili strict=626`, `porin-cyt/OM-βB=129`; raw `250–600 aa` hyp=`3093`) |
| **Step 2 — Localization & Topology Gate** | **`716` KEEP** / **`41` DISCARD** (cytoplasmic, no SP/TM) |
| **Step 3 — Sensitivity & Threshold Triage** | **`20` / `27` strains triggered** (`0.67`/`1.00` crossing, sole missing conduit, or `Δs ≥ 0.15`) |
| **Step 4 — Genomic Neighborhood (`±5` same-strand)** | **`684`** candidates mapped (**`39` `DIET_cluster`**!) |
| **Step 5 — Pfam/InterPro & 3D Strict Gate** | **`7` `putative_structure_recovered(*)`**, `7` total putative, `6` `rejected_false_positive`, `645` pending AFDB/ColabFold |
| **Step 6 — Experimental-Negative Veto** | **`son` (*S. oneidensis* MR-1)** vetoed (`REJECTED_EXPERIMENTAL_NEGATIVE_VETO`, Holmes et al. 2022) |

## 2. Strain-Level Sensitivity & Evidence-Tier Table (`27 / 27`)

| Code | `s_annot` | `s_with` | `Δs` | Trigger? | Putative Rec | Rej FP | Pend 3D | Upgraded Tier |
|---|---:|---:|---:|---|---:|---:|---:|---|
| `cgt` | `0.00` | `0.50` | `+0.50` | `YES` | `0` | `0` | `22` | **`pending_structure_check`** |
| `ckl` | `0.50` | `0.75` | `+0.25` | `YES` | `0` | `0` | `21` | **`pending_structure_check`** |
| `dpr` | `0.75` | `1.00` | `+0.25` | `YES` | `0` | `2` | `15` | **`confirmed_annotated`** |
| `dsy` | `0.75` | `1.00` | `+0.25` | `YES` | `0` | `0` | `30` | **`confirmed_annotated`** |
| `gme` | `1.00` | `1.00` | `+0.00` | `NO` | `5` | `2` | `14` | **`confirmed_annotated`** |
| `gsu` | `1.00` | `1.00` | `+0.00` | `NO` | `0` | `0` | `16` | **`confirmed_annotated`** |
| `mac` | `1.00` | `1.00` | `+0.00` | `NO` | `0` | `0` | `54` | **`confirmed_annotated`** |
| `mba` | `0.00` | `0.50` | `+0.50` | `YES` | `0` | `0` | `45` | **`pending_structure_check`** |
| `mbg` | `0.00` | `0.50` | `+0.50` | `YES` | `0` | `0` | `18` | **`pending_structure_check`** |
| `mcj` | `0.00` | `0.50` | `+0.50` | `YES` | `0` | `0` | `19` | **`pending_structure_check`** |
| `metz` | `0.00` | `0.50` | `+0.50` | `YES` | `0` | `0` | `22` | **`pending_structure_check`** |
| `mfi` | `0.00` | `0.50` | `+0.50` | `YES` | `0` | `0` | `19` | **`pending_structure_check`** |
| `mhu` | `0.25` | `0.50` | `+0.25` | `YES` | `0` | `0` | `27` | **`pending_structure_check`** |
| `mma` | `0.25` | `0.75` | `+0.50` | `YES` | `0` | `0` | `26` | **`pending_structure_check`** |
| `mmp` | `0.00` | `0.25` | `+0.25` | `YES` | `0` | `0` | `30` | **`pending_structure_check`** |
| `mth` | `0.25` | `0.50` | `+0.25` | `YES` | `0` | `0` | `19` | **`pending_structure_check`** |
| `mthr` | `0.00` | `0.50` | `+0.50` | `YES` | `0` | `0` | `25` | **`pending_structure_check`** |
| `mvc` | `0.00` | `0.50` | `+0.50` | `YES` | `0` | `0` | `26` | **`pending_structure_check`** |
| `pae` | `0.75` | `1.00` | `+0.25` | `YES` | `1` | `1` | `60` | **`confirmed_annotated`** |
| `ppu` | `0.75` | `0.75` | `+0.00` | `NO` | `0` | `0` | `11` | **`confirmed_annotated`** |
| `pth` | `0.00` | `0.50` | `+0.50` | `YES` | `0` | `0` | `33` | **`pending_structure_check`** |
| `rfr` | `1.00` | `1.00` | `+0.00` | `NO` | `0` | `1` | `17` | **`confirmed_annotated`** |
| `sat` | `0.75` | `1.00` | `+0.25` | `YES` | `1` | `0` | `19` | **`confirmed_annotated`** |
| `sfu` | `0.75` | `1.00` | `+0.25` | `YES` | `0` | `0` | `22` | **`confirmed_annotated`** |
| `smar` | `1.00` | `1.00` | `+0.00` | `NO` | `0` | `0` | `19` | **`confirmed_annotated`** |
| `son` | `1.00` | `1.00` | `+0.00` | `NO` | `0` | `0` | `0` | **`REJECTED_EXPERIMENTAL_NEGATIVE_VETO`** |
| `swo` | `0.00` | `0.25` | `+0.25` | `YES` | `0` | `0` | `16` | **`pending_structure_check`** |

## 3. Notable Step 5 Structure/Domain Highlights

| Code | Locus | Motif | Localization | Operon | `pLDDT` | `E`-value | `qcov` | Target | Tier |
|---|---|---|---|---|---:|---:|---:|---|---|
| `dpr` | `DESPR_RS04265` | `multiheme_ge4;porin_cyto_or_om_bb` | `TM_anchored(n=1,UniProt)` | `general_redox` | `90.12` | `2.451` | `0.12` | `7c1y-assembly1.cif.gz_B Pseudour` | `rejected_false_positive` |
| `dpr` | `DESPR_RS06970` | `multiheme_ge4;porin_cyto_or_om_bb` | `SignalP_SP(UniProt)+TM=0` | `isolated` | `88.12` | `2.029` | `0.05` | `AF-Q6KZ41-F1-model_v6 Ribonuclea` | `rejected_false_positive` |
| `gme` | `GMET_RS18345` | `multiheme_ge4;porin_cyto_or_om_bb` | `SignalP_SP(UniProt)+TM=0` | `DIET_cluster` | `84.25` | `1.081e-11` | `0.83` | `7tfs-assembly1.cif.gz_A-1 Cryo-E` | `putative_structure_recovered(*)` |
| `gme` | `GMET_RS06025` | `multiheme_ge4;porin_cyto_or_om_bb` | `SignalP_SP(UniProt)+TM=0` | `DIET_cluster` | `80.56` | `5.559` | `0.13` | `AF-A8YW74-F1-model_v6 Adenosylco` | `rejected_false_positive` |
| `gme` | `GMET_RS02710` | `epili_strict` | `Sec_Tat_Secreted_BIOPHYS(S` | `isolated` | `88.19` | `3.105e-09` | `0.72` | `2czs-assembly1.cif.gz_A Crystal ` | `putative_structure_recovered(*)` |
| `gme` | `GMET_RS04565` | `multiheme_ge4` | `SignalP_SP(UniProt)+TM=0` | `DIET_cluster` | `70.69` | `6.35e-23` | `0.86` | `AF-A0A212PHI6-F1-model_v6 Unchar` | `candidate_needs_review` |
| `gme` | `GMET_RS04570` | `multiheme_ge4;porin_cyto_or_om_bb` | `SignalP_SP(UniProt)+TM=0` | `DIET_cluster` | `81.62` | `3.097e-21` | `0.91` | `AF-D7ALQ0-F1-model_v6 C-type pol` | `putative_structure_recovered(*)` |
| `gme` | `GMET_RS04655` | `multiheme_ge4;porin_cyto_or_om_bb` | `SignalP_SP(UniProt)+TM=0` | `isolated` | `75.50` | `1.888e-17` | `0.54` | `8d9m-assembly1.cif.gz_A-1 Cryo-E` | `candidate_needs_review` |
| `gme` | `GMET_RS08570` | `multiheme_ge4;porin_cyto_or_om_bb` | `Sec_Tat_Secreted_BIOPHYS(S` | `isolated` | `84.75` | `0.08319` | `0.35` | `4hs6-assembly2.cif.gz_H Hepatitu` | `rejected_false_positive` |
| `gme` | `GMET_RS04140` | `multiheme_ge4` | `SignalP_SP(UniProt)+TM=0` | `general_redox` | `75.56` | `2.584e-17` | `0.99` | `AF-A0A0C1TQG3-F1-model_v6 Cytoch` | `putative_structure_recovered(*)` |
| `gme` | `GMET_RS03005` | `multiheme_ge4;porin_cyto_or_om_bb` | `SignalP_SP(UniProt)+TM=0` | `general_redox` | `83.81` | `4.416e-78` | `1.00` | `AF-Q39Y30-F1-model_v6 Cytochrome` | `candidate_needs_review` |
| `gme` | `GMET_RS02990` | `multiheme_ge4;porin_cyto_or_om_bb` | `SignalP_SP(UniProt)+TM=0` | `general_redox` | `76.00` | `1.788e-50` | `1.00` | `AF-A0A0B5BBW0-F1-model_v6 Cytoch` | `putative_structure_recovered(*)` |
| `pae` | `PA0007` | `porin_cyto_or_om_bb` | `Sec_Tat_Secreted_BIOPHYS(S` | `isolated` | `93.25` | `2.897e-35` | `0.96` | `AF-P55493-F1-model_v6 Uncharacte` | `candidate_needs_review` |
| `pae` | `PA2481` | `porin_cyto_or_om_bb` | `Sec_Tat_Secreted_BIOPHYS(S` | `general_redox` | `93.19` | `4.815e-46` | `1.00` | `AF-A4VND8-F1-model_v6 Thiosulfat` | `putative_structure_recovered(*)` |
| `pae` | `PA4371` | `porin_cyto_or_om_bb` | `Sec_Tat_Secreted_BIOPHYS(S` | `DIET_cluster` | `94.00` | `0.5078` | `0.11` | `7cs1-assembly1.cif.gz_B Aminogly` | `rejected_false_positive` |
| `rfr` | `RFER_RS14575` | `multiheme_ge4;porin_cyto_or_om_bb` | `Sec_Tat_Secreted_BIOPHYS(S` | `isolated` | `87.25` | `0.001521` | `0.38` | `AF-P10361-F1-model_v6 Cellular t` | `rejected_false_positive` |
| `sat` | `SYN_RS00465` | `multiheme_ge4;porin_cyto_or_om_bb` | `Sec_Tat_Secreted_BIOPHYS(S` | `general_redox` | `84.81` | `6.49e-06` | `0.80` | `1sp3-assembly1.cif.gz_A Crystal ` | `putative_structure_recovered(*)` |
