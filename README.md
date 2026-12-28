# DIET-SynCom Pipeline (v3) — Genomes & Reactions to Consortium Specification

A 13-stage, gated computational pipeline taking **27 genome assemblies** and curated anaerobic digestion reactions to a ranked, falsifiable in-silico consortium specification (*preliminary design, pending experimental calibration*).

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
| **03** | Screens (CARD, AMRFinderPlus, VFDB, BacMet, geNomad, antiSMASH, QS) | **SKIPPED** (user decision) | No formal antagonism veto / BSL table recorded |
| **04** | Filter (3 pools, cited cuts, candidate consortium list) | Pending | Excluded numbers documented |
| **05** | GEMs (published, CarveMe, archaeal route, gapseq shortlist, `e-` exchange) | Pending | Non-zero biomass |
| **06** | **GATE 1** (MEMOTE, mass/charge balance, no ATP cycles, CH₄ test) | Pending | **Gate 1 + Stop-check B** |
| **07** | Baseline (pFBA, FVA, auxotrophy scan, obligate-syntrophy flags) | Pending | Baseline envelopes |
| **08** | Pairs + ΔG′ (SMETANA, MIET vs DIET coupling, eQuilibrator) | Pending | `ΔG′ < 0` required exchanges |
| **09** | **GATE 2** (PyCoMo, SteadyCom, sweeps, LOO `Δ_i`, CCI, validity tests) | Pending | **Gate 2 + Stop-check C** |
| **10** | DIET structure *(optional)* (ColabFold, Foldseek) | Pending | Competence calls (pLDDT ≥ 70) |
| **11** | Dynamics (dFBA, SciPy, gas-liquid `kLa`, top 3 + controls) | Pending | Mass & COD balance close |
| **12** | Spec (consortium specification + 7 bench falsification tests) | Pending | Stranger can rebuild it |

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
- **Visual flowchart:** [output/pipeline_flowchart.md](output/pipeline_flowchart.md)
- **Limitations & resolution tracker:** [output/pipeline_limitations_tracker.md](output/pipeline_limitations_tracker.md)
- **Decisions & thresholds:** [config/pipeline_config.json](config/pipeline_config.json) · [config/decisions_before_stage0.md](config/decisions_before_stage0.md)
- **Master Stage 0 table (with verbatim rule):** [stages/00_modules/output/step06_module_table_with_rule_header.md](stages/00_modules/output/step06_module_table_with_rule_header.md)
