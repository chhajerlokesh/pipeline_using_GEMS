# Preliminary in-silico consortium design, pending experimental calibration

> **IMPORTANT NAMING & SCOPE NOTICE (PDF p. 21):** This document specifies a **preliminary in-silico consortium design, pending experimental calibration**. It is **NOT** a calibrated, sensor-linked bioreactor system — there are no sensors, wet-lab reactor data, or experimental kinetic fits yet.
> **Generated (UTC):** `2027-01-01T14:46:35Z` | **Pipeline:** `DIET-SynCom v3` (Stages `00–12`, v2 remediated) | **Unique evidence-tagged rows:** **`268`** (zero duplicates)

## 1. Executive Summary & Honest Gate Status
| Gate / Stage | Strict Status | Key Quantitative Result |
|---|---|---|
| **Stage 00 Modules** | **`PASS`** | 11 balanced rxns, 49/49 KEGG=MetaCyc, 8 locked modules |
| **Stage 01 Genomes** | **`PASS_WITH_DOCUMENTED_GAPS`** | 27/27 CheckM2 (>90/<5); FastANI 26/27; metz TYGS pending |
| **Stop-check A (Stage 2)** | **`PASS_WITH_DOCUMENTED_GAPS`** | M1-M5 >=1 full carrier; 6 acetoclasts vs 5 hydrog. FPs; 2/30 AFDB pending GPU |
| **Stage 03 Overall** | **`INCOMPLETE`** | Only 3.2 VFDB executed; CARD/AMRFinder/BacMet/geNomad/antiSMASH/QS skipped |
| **Stage 04 Filter v2** | **`PASS`** | 109-DOI kinetics, 2,659 consortia (2,652 Pool A + 7 Pool B), 18 active GEMs |
| **Stage 05 GEMs** | **`PASS`** | 18/18 SBML L3V1 FBCv2, ATPM=0, 0 SBML err, 11/11 DIET dQ=0 & 5/5 cof |
| **Stop-check B / Gate 1 (Stage 6)** | **`PASS_WITH_DOCUMENTED_GAPS`** | 18/18 stoich & 100% Mbal/Cbal, mean MEMOTE 88.56%, 0 real EGCs, 100/109 pheno |
| **Stage 07 Baseline** | **`PASS`** | 18/18 mu=0.014-0.106, CFF mth 31->2, eQuilibrator 35/55C, 9 true AUX / 21 gap |
| **Stage 08 Pairs + dG'** | **`PASS_WITH_DOCUMENTED_GAPS`** | 55/55 SMETANA, 99/110 SteadyCom, 10/11 old-INFEASIBLE proven, dpr+mbg @0.0005 only |
| **Stop-check C (Stage 9)** | **`STOP_CHECK_C_FAIL_STRICT_T1`** | T1 strict 0/4 FAIL; T2 nom 12/14 / tight 14/14; T3 7/8+1 tie; T4 0.8003; T5 41/41 |
| **GATE 2 (Stage 9.9)** | **`CONDITIONAL_HOLD_PENDING_T1_AND_SAFETY`** | 26 KEEP, 5 KEEP_WITH_FLAG, 0 DROP (conditional on T1 & Stage 3) |
| **Stage 10 DIET Structure** | **`COMPLETE_CAPPED_AT_PARTIAL`** | 132 cands, 86 AFDB pLDDT>=70, 78 Foldseek (62/62 API OK, 0 err, 562 hits, 52 HC), 3 4/4 e-pili, 51 inferred cyt spacings; 8/8 graded (6 partial, 2 unsupported) |
| **Stage 11b Remediated (11.7-11.8)** | **`PASS_ALL_STRICT_CHECKS`** | Non-circular COD<=0.0273% (std142<=0.399%), C<=0.0065%, 0 LP/ODE fail, 1.0 atm vent, 29/29 CSV, 4/4 executed nb, PASS=55/TRACE_AA=2/FAIL=0 |

## 2. Recommended Preliminary Consortium Portfolio (Step 12.1 — `M5` Restored & Verified!)

| Consortium | Mode | Role | Members (`K`) | `M1–M5` | Redundant (≥2) | Sole (1) | Flags | CCI (`raw / −0.05 / −0.10`) | SPOF |
|---|---|---|---|---|---|---|---|---|---|
| `Pool_A_K5_02154` | DIET | `PRIMARY_POOL_A_DIET_VIRTUAL_TIE1_0SPOF` | `dpr,gme,mac,mma,sfu` (5) | 5/5 (M1,M2,M3,M4,M5) | `M1,M2,M3,M4,M5,M6a` | `none` | 1 | `0.9097 / 0.8597 / 0.8097` | `none` |
| `Pool_A_K5_01536` | DIET | `PRIMARY_POOL_A_DIET_RAW_AND_PEN005_TIE1` | `gme,mcj,mma,mvc,sfu` (5) | 5/5 (M1,M2,M3,M4,M5) | `M2,M3,M4,M5,M6a` | `M1` | 1 | `0.9094 / 0.8594 / 0.8094` | `gme` |
| `Pool_A_K3_00615` | DIET | `PRIMARY_POOL_A_DIET_STRICT_KEEP_0FLAG` | `gme,mma,sfu` (3) | 5/5 (M1,M2,M3,M4,M5) | `M2,M6a` | `M1,M3,M4,M5` | 0 | `0.8350 / 0.8350 / 0.8350` | `mma` |
| `Pool_A_K5_01532` | MIET | `PRIMARY_POOL_A_MIET_STRICT_KEEP_0FLAG_0SPOF` | `gme,mcj,mfi,mma,sfu` (5) | 5/5 (M1,M2,M3,M4,M5) | `M2,M4,M5,M6a` | `M1,M3` | 0 | `0.8586 / 0.8586 / 0.8586` | `none` |
| `Pool_A_K5_01147` | MIET | `PRIMARY_POOL_A_MIET_RAW_TOP1_0SPOF` | `dpr,gme,mfi,mma,mvc` (5) | 5/5 (M1,M2,M3,M4,M5) | `M2,M3,M4,M5,M6a` | `M1` | 2 | `0.8688 / 0.7688 / 0.6688` | `none` |
| `Pool_B_K4_00007` | MIET | `PRIMARY_POOL_B_55C_MIET_TOP1` | `metz,mth,mthr,pth` (4) | 4/5 (M1,M2,M4,M5) | `M4,M6a` | `M1,M2,M5` | 1 | `0.8577 / 0.8077 / 0.7577` | `mthr,pth` |
| `Pool_B_K3_00005` | MIET | `RUNNER_UP_POOL_B_55C_MIET` | `metz,mthr,pth` (3) | 4/5 (M1,M2,M4,M5) | `M4,M6a` | `M1,M2,M5` | 1 | `0.8528 / 0.8028 / 0.7528` | `mthr,pth` |
| `Pool_A_K4_01955` | DIET | `SUBCONSORTIUM_02154_MINUS_MAC_REDUNDANCY_TEST` | `dpr,gme,mma,sfu` (4) | 5/5 (M1,M2,M3,M4,M5) | `M1,M2,M6a` | `M3,M4,M5` | 1 | `NOT_IN_CORE51 / NOT_IN_CORE51 / NOT_IN_CORE51` | `NOT_IN_CORE51` |
| `Pool_A_K2_00010` | DIET | `LITERATURE_CONTROL_DIET_2M` | `gme,mba` (2) | 3/5 (M2,M4,M5) | `M6a` | `M2,M4,M5` | 0 | `0.6398 / 0.6398 / 0.6398` | `gme,mba` |
| `Pool_A_K2_00038` | MIET | `LITERATURE_CONTROL_MIET_2M` | `mhu,sfu` (2) | 3/5 (M1,M2,M4) | `M6a` | `M1,M2,M4` | 0 | `0.5439 / 0.5439 / 0.5439` | `mhu,sfu` |
| `Pool_B_K2_00002` | MIET | `LITERATURE_CONTROL_POOL_B_2M` | `mth,pth` (2) | 3/5 (M1,M2,M4) | `M6a` | `M1,M2,M4` | 0 | `0.5867 / 0.5867 / 0.5867` | `mth,pth` |

> **Supplemental Gate-2 Addendum:** `Pool_A_K5_02154` (virtual `#1` DIET tie, `0.9097`, `0` SPOF) and `Pool_A_K4_01955` (`−mac` sub-consortium, `CH₄ = 6.5891`) were outside Stage 9.9's 9-consortium table; their 5-criterion review is recorded in [step12_01_02154_01955_gate2_addendum.tsv](../step01_members_roles/step12_01_02154_01955_gate2_addendum.tsv) (still `CONDITIONAL_HOLD_PENDING_T1_AND_SAFETY`).
> **Salinity note:** **`0/11`** specified consortia contain both `mac` and `mcj` together (`01536`/`01532` pair salt-sensitive `mcj` with broad-range `mma`).
> **Quick choice:** **`Pool_A_K5_01532`** (`MIET`, `0` flags, `0` SPOF, `4/5` FVA overlap); **`Pool_A_K5_02154`** / **`Pool_A_K5_01536`** (`DIET` virtual tie `0.9097` vs `0.9094`, `ΔCCI = 0.0003`); **`Pool_A_K3_00615`** (`DIET`, `0` flags, `#1` at `-0.10/flag`); **`Pool_B_K4_00007`** (`55 °C`, runner-up `00005`).

## 3. Complete Interactions & DIET Overtake Threshold (Step 12.2)
- **`61` pairs (`100%` of `C(K,2)`):** `H2_COMPETITOR=1`, `METH_METH=13`, `OX_METH=37`, `OX_OX=10` — [step12_02_pairwise_interactions.tsv](../step02_interactions/step12_02_pairwise_interactions.tsv).
- **DIET overtakes MIET on `μ*`:** **`16/21`** raw at `≤ 40 mmol e⁻/gDW/h`, `2/21` at `≤ 5`, `2/21` at `≤ 80`, plus `02155` corrected from `≤ 0` GLPK artifact (Stage 9.10). On **`CH₄` flux at `μ*`**: **`18/21` `NEVER_IN_0_80`**.

## 4. Risk Register (Step 12.3)
- **`19` structured risks** in [step12_03_risk_register.tsv](../step03_risks/step12_03_risk_register.tsv) (incl. `R-08` clarified `0/11` `mac+mcj`, `R-17` `sfu 4.99%`, `R-18` `6` diff-strain KEGG, `R-19` `METH_METH` + `0.0003` CCI tie).

## 5. Regime-Separated Ranges & Envelopes (Step 12.4)
- Tables: [step12_04_performance_envelopes.tsv](../step04_ranges/step12_04_performance_envelopes.tsv), [step12_04_envelopes_by_regime.tsv](../step04_ranges/step12_04_envelopes_by_regime.tsv), [step12_04_abundance_ranges.tsv](../step04_ranges/step12_04_abundance_ranges.tsv). `NOMINAL_CORE` is strictly separated from stress, `OAT`, and `Δt` convergence runs (incl. `SCEN_01532_MIET_H2pulse_24h` explanation).

## 6. Evidence-Class Breakdown (Step 12.5 — Zero Duplicates)
| Evidence Class (PDF p. 20) | Count |
|---|---:|
| **`Design constraint`** | `12` |
| **`Literature-informed hypothesis`** | `70` |
| **`Model-predicted`** | `168` |
| **`To be computed`** | `18` |

Per-row table: [step12_05_spec_rows_evidence_tagged.tsv](step12_05_spec_rows_evidence_tagged.tsv).

## 7. Ordered Falsification Plan — Seven Bench Measurements (Step 12.6)
Full protocol: [step12_06_falsification_plan.md](../step06_falsification/step12_06_falsification_plan.md) · **Per-member Measurement #6 dropouts (`30` rows):** [step12_06_meas6_per_member_dropouts.tsv](../step06_falsification/step12_06_meas6_per_member_dropouts.tsv).

| # | Measurement | Unit | Evidence Class |
|---:|---|---|---|
| 1 | Donor substrate and acetate over a batch (co-culture vs donor alone) | `mM over time (h)` | Model-predicted |
| 2 | CH4 yield and production rate against Buswell theory | `mol CH4 / mol substrate; mmol/L/h` | Model-predicted |
| 3 | Relative abundance of every member over time | `% of community or gene copies/mL` | Model-predicted |
| 4 | Dissolved H2 and formate concentrations | `uM dissolved (and equivalent Pa via Henry's law)` | Model-predicted |
| 5 | DIET specificity assay (conductive amendment, H2-incompetent acceptor, deficient donor) | `CH4 rate (mmol/L/h) and lag time (h)` | Literature-informed hypothesis |
| 6 | Leave-one-out drop-out of each redundant member (per-member predictions!) | `CH4 rate retained (%) relative to intact consortium` | Model-predicted |
| 7 | Simultaneous rank-order test of top three consortia plus MIET benchmark | `CH4 rate (mmol/L/h), growth (h-1), visual/rank comparison (NO p-value for n=4!)` | Model-predicted |

## 8. How a Stranger Can Rebuild This Design (Step 12.7 — Exact Replay Commands)
- **Repository:** `https://github.com/chhajerlokesh/pipeline_using_GEMS` (`main`, `git HEAD = 8bff34571bab8c5be91934944267078beb2f518c`; Stages `03–12` uncommitted locally).
- **Environments:** `code/envs/gem_carveme_from_history.yml`, `memote_env_from_history.yml`, `eq_env_from_history.yml`.
- **Direct Python path for `gem_carveme` (avoids `micromamba run` prefix bug):** `/Users/lokeshchhajer/.local/share/mamba/envs/gem_carveme/bin/python`
- **Key model/report folders:** `stages/06_qc/output/step06b_polished/*.xml` (`18` GEMs, mean MEMOTE `88.56%`), `stages/06_qc/output/step06b_memote_final/*.html` (`18` HTML reports), `stages/09_gate2/output/step02_community_models/*.xml` (`16` PyCoMo XMLs), `code/stage11/stage11_dfba_walkthrough_v2.ipynb` (`4/4` executed cells).

```bash
# 1. Verify raw inputs and full Stage 00-12 SHA-256 manifest
(cd raw-data && shasum -a 256 -c SHA256SUMS.txt)
shasum -a 256 -c analysis/STAGE_00_TO_12_SHA256SUMS.txt

# 2. Replay Stage 0 offline (Python 3 stdlib)
for s in code/stage00/stage00_step0*.py; do python3 "$s"; done

# 3. Replay Stage 9.10 & 9.11 (gem_carveme direct binary)
PY_GEM=/Users/lokeshchhajer/.local/share/mamba/envs/gem_carveme/bin/python
"$PY_GEM" code/stage09/stage09_step10_resolve_all.py
"$PY_GEM" code/stage09/stage09_step11_fix_abundances_and_timeouts.py

# 4. Replay Stage 11b remediated dFBA + independent validation (~8 min)
"$PY_GEM" code/stage11/stage11_step07_remediated_dfba.py
"$PY_GEM" code/stage11/stage11_step08_independent_validation.py

# 5. Replay Stage 12 documentation package (Python 3 stdlib; note 12.6 runs before 12.5)
python3 code/stage12/stage12_step01_members_and_roles.py
python3 code/stage12/stage12_step02_interactions.py
python3 code/stage12/stage12_step03_risk_register.py
python3 code/stage12/stage12_step04_ranges_envelopes.py
python3 code/stage12/stage12_step06_falsification_plan.py
python3 code/stage12/stage12_step05_evidence_and_spec.py
python3 code/visualizer/build.py
python3 code/stage12/stage12_step07_vc_and_checksums.py
```

- **Stage 3 immutability note:** Only Step `3.2` (`VFDB`) was executed (`INCOMPLETE`); `code/stage03/stage03_step03_amr_diamond.py` is an empty `0`-byte stub left untouched per user instruction.
