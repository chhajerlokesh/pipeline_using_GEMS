# Stage 12 — Step 12.7: Version-Control Hygiene & Reproducibility Package (v2 Remediated)

> **Designation:** Preliminary in-silico consortium design, pending experimental calibration.
> **Generated (UTC):** `2027-01-01T14:46:58Z` | **Git commit/push executed:** **`NO`**

## Hygiene & Integrity Checks
- **`.gitignore` required patterns present:** `7/7` (missing: `NONE`)
- **`TRIAL/` dirs:** `0` | **`__MACOSX/` dirs:** `0` | **`.DS_Store` files:** `19` (unignored: **`0`**) | **Tracked junk:** **`0`**
- **Stage 3 immutability (`3/3` VFDB TSV hashes match):** `vfdb_ok=True` (`3/3`), `no_amr=True`, `stage03_step03_amr_diamond.py=0-byte empty stub (untouched per user; excluded from manifest)`
- **Prior `STAGE_03_TO_09_SHA256SUMS.txt` delta (preserved untouched):** `['UPDATED:config/decision_log.md', 'UPDATED:config/pipeline_config.json']`
- **Wording check (zero forbidden wording hits across Stage 12 outputs):** **`0`**
- **Git state:** `branch=main`, `HEAD=8bff34571bab8c5be91934944267078beb2f518c`, uncommitted entries = **`55`**
- **Expanded `STAGE_00_TO_12_SHA256SUMS.txt` scope:** ALL non-empty `code/stage*/*.py` scripts, `code/reports/build_final_results_pdf.py`, `code/envs/*.yml`, `raw-data/{SHA256SUMS.txt,SOURCE_PROVENANCE.txt}`, `18` single-strain SBMLs, `18` `MEMOTE` HTML reports, `20` `PyCoMo` community SBMLs (11/11 portfolio), `29` Stage 11b CSVs, Stage 9.12/10.3/11c gap-fix outputs, `README.md`, `REPRODUCIBILITY.md`, `output/pipeline.html`, trackers, and all Stage 12 deliverables (exact verified count recorded in [stage12_completion_audit.txt](../../analysis/stage12_completion_audit.txt) and [reproducibility_manifest_v2.json](../../../../analysis/reproducibility_manifest_v2.json)).
- **Excluded intentionally (non-circularity & Stage 3 rule):** `code/stage03/stage03_step03_amr_diamond.py` (`0`-byte stub, untouched) and `step12_07_deliverables_inventory.tsv` (generated from this manifest).
