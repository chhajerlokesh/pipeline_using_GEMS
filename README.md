# DIET-SynCom Pipeline (v3) — Genomes & Reactions to Consortium Specification

A 13-stage, gated computational pipeline taking **27 genome assemblies** and curated anaerobic digestion reactions to a ranked, falsifiable in-silico consortium specification (*preliminary design, pending experimental calibration*).

[Open the interactive pipeline map](output/pipeline.html) · Open the file locally in a browser to explore stages, preview tables and follow file links. Refresh the snapshot with `python3 code/visualizer/build.py`.

## Directory Map

```text
Pipeline_using_GEMS/
├── raw-data/            # Immutable master backup of source files + SHA256SUMS.txt + SOURCE_PROVENANCE.txt (.fna gitignored)
├── config/              # Central JSON config & the 6 pre-Stage-0 decisions/thresholds
├── code/
│   ├── stage00/         # 8 Stage 0 Python scripts (stdlib only)
│   └── stage01..12/     # Per-stage scripts (envs/ and notebooks/ added as needed)
├── stages/
│   ├── 00_modules/      # raw-data/ (incl. offline KEGG & MetaCyc caches), input/, output/, analysis/
│   ├── 01_genomes/      # 27 .fna FASTAs staged in raw-data/genome_data/
│   └── 02..12_*/        # Same 4 subfolders per stage: raw-data/, input/, output/, analysis/
├── output/              # Master flowchart (pipeline_flowchart.md) & limitations tracker (pipeline_limitations_tracker.md)
└── analysis/            # Cross-stage audits & stop-check summaries
```

## Pipeline Status

| Stage | Name | Status | Key Gate / Stop-Check |
|---|---|---|---|
| **00** | Modules (reactions, EC/KO, `R_m`, membership rule, MIET/DIET) | **COMPLETE — 7/7 PASS** | `15/15` deliverables verified |
| **01** | Genomes (inventory, QUAST, CheckM2, GTDB API, FastANI, TYGS, names) | **COMPLETE — 7/7 PASS** | `27/27` QC pass; `metz` flagged for TYGS |
| **02** | Capability (PGAP/Prodigal 12/12, KEGG+DIAMOND scores, 227 KOs, AFDB 28/30, Foldseek **26/26** + 72 filtered + 9 GFF3/FAA patched, Addendum `v1.1`, `M5`/`M6b`, `C_m`) | **COMPLETE — 8/8 steps** (all high & medium issues resolved) | **Stop-check A:** `PASS` (`M1=5` incl. `sfu`/`dpr`/`pth`) ([stop_check_A.txt](analysis/stop_check_A.txt)) |
| **03** | Screens (**Step 3.2 `VFDB` via `DIAMOND 2.2.9` DONE**; `3.1, 3.3–3.8` skipped) | **`INCOMPLETE`** *(`3.2` only)* | **`0` strict hits in `18/18` active Pool A/B**; `pae=408`, `smar=52`, `ppu=170` in Pool C *(untouched per user)* ([audit](stages/03_screens/analysis/step02_vfdb_audit.txt)) |
| **04** | Filter (`v2`: O₂, 35 °C/55 °C, pH/NaCl, substrates, **109-DOI kinetics**, BSL+VFDB, `itertools` list, ledger) | **COMPLETE — 8/8 PASS (`v2`)** (`21/21` + `v1` snapshot) | **`2,659` frozen consortia** (`2,652` Pool A [`742` strict `KEEP`] + `7` Pool B); **`18` active GEMs**; `0` `mmp+mcj` clashes ([diff](stages/04_filter/output/step08_v1_vs_v2_diff.md)) |
| **05** | GEMs (`4` Published + `14` `gapseq 2.1.0`; **`5.1–5.9` remediated**, `14 ModelSEED + 4 BiGG`, `O₂=0`, `mac`/`mba` charges restored, `M4/M5` fixed, `DIET` `e⁻` wired) | **COMPLETE & REMEDIATED — 9/9 PASS** | **`18/18` SBML L3V1 FBCv2** (`ATPM=0`, `0` SBML err, `μ=0.02–0.22 h⁻¹`, `11/11` `DIET ΔQ=0`/`5/5` cof/guild PASS; [summary](stages/05_gems/output/step09_remediated/step09_remediation_summary.md) · [audit](stages/05_gems/analysis/step09_remediation_audit.txt)) |
| **06** | **GATE 1** (`MEMOTE 0.17.0` `6.1→6.6→6.6b`, `100%` Mbal/Cbal, `1,133` canon flips, `15`-sink EGC `0`, `109` pheno, `11/11` `CH₄`, `mac/mba` MIRIAM+SBO backfill) | **`PASS_WITH_DOCUMENTED_GAPS`** | **Gate 1 / Stop-check B:** **`18/18` `84.98–89.51%` (mean `88.56%`)**, `100/109` pheno (`2` gaps), `0` real EGCs, `gsu` fum ferm `0.442` ([stop_check_B.txt](analysis/stop_check_B.txt) · [6.6b](stages/06_qc/output/step06b_memote_final/step06b_memote_final_comparison.md)) |
| **07** | Baseline (`50`-DOI basal anoxic medium, `pFBA`, `FVA 0.95/0.90` + **`cycleFreeFlux`**, **`7.3b` `eQuilibrator 3.0`**, `18×31` auxotrophy + **KO cross-check**, `42`-run `NR` sweep, `mbg`/`gsu` diag, syntrophy) | **COMPLETE — `7/7` PASS** (`7.1–7.5`, `7.3b`, `7.6`) | **`18/18` `μ=0.014–0.106 h⁻¹`**, `mth` CFF **`31→2`**, `M1` `pH₂` **`0.39–8.25 Pa`** (`35 °C`) / **`1.39–26.65 Pa`** (`55 °C`), **`9` true AUX / `21` gap**, `mbg` `Gly+Ser`, `7/7` sink-dep ([7.1](stages/07_baseline/output/step01_medium/step01_medium_bounds_18_models.md) · [7.2](stages/07_baseline/output/step02_pfba/step02_pfba_summary_18_models.md) · [7.3](stages/07_baseline/output/step03_fva/step03_fva_summary_18_models.md) · [7.3b](stages/07_baseline/output/step06_deep_solve/step03b_equilibrator_dg_35C_55C.md) · [7.4](stages/07_baseline/output/step04_auxotrophy/step04_auxotrophy_matrix_18x31.md) · [7.5](stages/07_baseline/output/step05_syntrophy/step05_obligate_syntrophy_flags.md) · [7.6](stages/07_baseline/analysis/step06_deep_solve_audit.txt)) |
| **08** | Pairs + `ΔG′` (`8.0–8.5` + **`8.6`** exact `SteadyCom`, conserved `e_diet_pool`, `35 °C` box, `55 °C` van 't Hoff, `38`-met audit) | **COMPLETE & RESOLVED — `7/7` PASS** (`8.0–8.6`) | **`55/55` `SMETANA`**, **`99/110` exact `SteadyCom`** (`e⁻` err **`3.55e-15`**), **`12` BOTH / `36` MIET-only / `3` NEITHER / `4` CUT**, `gme+mba` **`15.7×`** (`μ*=0.0687`), `gme+mcj` **`CH₄=1.11`**, `35 °C` **`pH₂ 0.39–4.85 Pa`, `[For]≤3.99 µM`** ([8.1](stages/08_pairs_dg/output/step01_smetana/step01_smetana_mip_mro_55.md) · [8.4](stages/08_pairs_dg/output/step04_dg/step04_exchange_dg_35C_55C.md) · [8.6](stages/08_pairs_dg/output/step06_resolved/step06_pair_decisions_resolved.md) · [box](stages/08_pairs_dg/output/step06_resolved/step06_thermo_operating_box.md) · [vh55](stages/08_pairs_dg/output/step06_resolved/step06_vant_hoff_55C_comparison.md)) |
| **09** | **GATE 2** (`9.1–9.11`: gating, `PyCoMo 0.3.0`, `3,075` `SteadyCom`, OAT+LHS, LOO `Δ_i`, `CCI`/`CCI_adj`, `FVA` split, validity tests, Gate 2, `9.10–9.11` repairs) | **`CONDITIONAL_HOLD`** *(`T1 0/4 FAIL`, `Stage 3 INCOMPLETE`)* | **DIET #1 tie:** **`02154`** (`0.9097`, `0` SPOF) & **`01536`** (`0.9094`); `0`-flag `00615` (`0.8350`) · **MIET `-0.05`:** **`01532`** (`0.8586`, `0`-flag/`0`-SPOF) · **`9.11`:** `0` neg X, `125/132` TA recovered (`7 TIME_LIMIT`), `T2@-0.005 14/14`, `T3 7/8+1 tie` ([9.10](stages/09_gate2/output/step10_resolved/step10_resolution_report.md) · [9.11](stages/09_gate2/output/step11_repaired/step11_fix_report.md) · [Stop-C](analysis/stop_check_C.txt) · [Matrix](analysis/validation_status_matrix.md)) |
| **10** | DIET structure *(optional, `10.1–10.5`: candidates, AFDB `pLDDT`, Foldseek, pilin/cyt metrics, competence calls)* | **COMPLETE — `5/5` *(capped `partial`)*** | **`8/8` shortlist graded** (`6 partial`, `2 unsupported`; **`gme/dpr/sfu` strong AFDB evidence**), `86/132 pLDDT≥70`, **`51` Foldseek HC**, **`3` `4/4` e-pili** (`gme` `59 aa, 13.56%`), **`51` inferred cyt spacings** ([10.4p](stages/10_diet_structure/output/step04_metrics/step10_04_pilin_metrics.md) · [10.4c](stages/10_diet_structure/output/step04_metrics/step10_04_cytochrome_metrics.md) · [10.5](stages/10_diet_structure/output/step05_competence/step10_05_diet_competence_calls.md) · [audit](stages/10_diet_structure/analysis/stage10_completion_audit.txt)) |
| **11** | Dynamics (`11.1–11.6` + **`11b: 11.7–11.8`** non-circular `COD/C`, `109-DOI` `Ks/μ_max`, zero-floor `ΔG′`, `1.0 atm` CSTR vent, convergence, exec `.ipynb` v2) | **REMEDIATED — `PASS_ALL_STRICT_CHECKS`** | **`57` sims** (`PASS=55, TRACE_AA=2, FAIL=0`), **non-circular `COD ≤ 0.0273%`** (`std142 ≤ 0.399%`), **`C ≤ 0.0065%`**, `0` LP/ODE fails, `29/29` CSV, `R11` `Prop` halted @ `8.25 Pa`, `R13b=0.00005`, `DIET Δt` `0.028%` / `MIET` `20.7%` ([11b report](stages/11_dynamics/output/step08_independent_validation/stage11b_independent_validation_report.md) · [conv](stages/11_dynamics/output/step07_remediated/step07_convergence_study.md) · [nb v2](code/stage11/stage11_dfba_walkthrough_v2.ipynb) · [audit](stages/11_dynamics/analysis/step08_independent_validation_audit.txt)) |
| **12** | Spec (`12.1–12.7` **v2 remediated**: `M5` fixed, `61/61` pairs, `19` risks, regime envelopes, `267` unique tagged rows, `30` Meas. #6 dropouts, expanded `00–12` SHA-256) | **COMPLETE — `7/7` v2** *(preliminary design)* | **All `P0–P2` audit bugs fixed**; `02154/01955` Gate-2 addendum, `18` MEMOTE HTML + `16` PyCoMo XML + `29` CSV + all scripts hashed ([spec](stages/12_spec/output/step05_specification/PRELIMINARY_IN_SILICO_CONSORTIUM_SPECIFICATION.md) · [tests](stages/12_spec/output/step06_falsification/step12_06_falsification_plan.md) · [audit](stages/12_spec/analysis/stage12_completion_audit.txt)) |

## Reproducing Completed Work

### Verify raw source data integrity
```bash
cd raw-data && shasum -a 256 -c SHA256SUMS.txt
```

### Re-run Stage 0 offline (Python 3 stdlib only — zero extra packages)
```bash
python3 code/stage00/stage00_step01_inventory.py
python3 code/stage00/stage00_step02_balance.py
python3 code/stage00/stage00_step03_ec_ko_check.py       # replays stages/00_modules/raw-data/kegg_cache/
python3 code/stage00/stage00_step04_lock_modules.py
python3 code/stage00/stage00_step05_marker_sets.py
python3 code/stage00/stage00_step06_membership_rule.py
python3 code/stage00/stage00_step07_transfer_scenarios.py
```
*(Note: `stage00_step03_metacyc_check.py` replays `metacyc_cache/`; the single multi-EC verification for `2.7.2.1` via `META:ACETATEKIN-RXN` is cached as `metacyc_getxml_ACETATEKIN-RXN.xml` and documented in `stages/00_modules/analysis/step03_metacyc_audit.txt`.)*

## Key Documentation
- **Validation & gate status matrix (single source of truth):** [analysis/validation_status_matrix.md](analysis/validation_status_matrix.md)
- **Reproducibility & checksums (`121` files):** [REPRODUCIBILITY.md](REPRODUCIBILITY.md) · [analysis/reproducibility_manifest.json](analysis/reproducibility_manifest.json) · [analysis/STAGE_03_TO_09_SHA256SUMS.txt](analysis/STAGE_03_TO_09_SHA256SUMS.txt)
- **Decisions & thresholds:** [config/pipeline_config.json](config/pipeline_config.json) · [config/decisions_before_stage0.md](config/decisions_before_stage0.md) · [config/decision_log.md](config/decision_log.md)
- **Visual flowchart & limitations tracker:** [output/pipeline_flowchart.md](output/pipeline_flowchart.md) · [output/pipeline_limitations_tracker.md](output/pipeline_limitations_tracker.md)
- **Master Stage 0 table (with verbatim rule):** [stages/00_modules/output/step06_module_table_with_rule_header.md](stages/00_modules/output/step06_module_table_with_rule_header.md)
