# Reproducibility Guide & Environment Manifest (`DIET-SynCom v3`)

- **Manifest JSON:** [reproducibility_manifest.json](file:///Users/lokeshchhajer/Documents/Pipeline_using_GEMS/analysis/reproducibility_manifest.json)
- **Checksums (Stages 03–09, `121` files):** [STAGE_03_TO_09_SHA256SUMS.txt](file:///Users/lokeshchhajer/Documents/Pipeline_using_GEMS/analysis/STAGE_03_TO_09_SHA256SUMS.txt)
- **Raw input checksums:** [raw-data/SHA256SUMS.txt](file:///Users/lokeshchhajer/Documents/Pipeline_using_GEMS/raw-data/SHA256SUMS.txt) · [stages/07_baseline/raw-data/SHA256SUMS.txt](file:///Users/lokeshchhajer/Documents/Pipeline_using_GEMS/stages/07_baseline/raw-data/SHA256SUMS.txt)
- **Validation status matrix:** [validation_status_matrix.md](file:///Users/lokeshchhajer/Documents/Pipeline_using_GEMS/analysis/validation_status_matrix.md)
- **Decision log:** [decision_log.md](file:///Users/lokeshchhajer/Documents/Pipeline_using_GEMS/config/decision_log.md)

## Git State Caveat
- **`git HEAD`:** `8bff34571bab8c5be91934944267078beb2f518c` (`main`) — commits Stages `00–02`.
- **Uncommitted local stages:** Stages `03–09`, `code/envs/`, `analysis/stop_check_{B,C}.txt`, `analysis/validation_status_matrix.*`, `analysis/reproducibility_manifest.json`, and `analysis/STAGE_03_TO_09_SHA256SUMS.txt` are **uncommitted** on disk (no commit/push performed without explicit user request).

## Hardware & Software Environment
- **OS / CPU:** macOS `27.0` (`26A428`), Apple Silicon `arm64`, `10` cores, `16 GB` RAM
- **System tools:** Python `3.9.6` (stdlib scripts), `diamond 2.2.9`, `micromamba 2.10.0_7`, Docker Desktop
- **Pinned conda env exports (`code/envs/`):**
  - `gem_carveme` ([gem_carveme_from_history.yml](file:///Users/lokeshchhajer/Documents/Pipeline_using_GEMS/code/envs/gem_carveme_from_history.yml)): `cobra 0.32.1`, `optlang 1.9.1`, `swiglpk 5.0.13`, `scipy 1.15.2`, `numpy 2.2.6`, `python-libsbml 5.21.1`, `pycomo 0.3.0`, `reframed 1.6.0`, `smetana 1.2.1`, `carveme 1.6.6`, `pyscipopt 6.2.1`
  - `memote_env` ([memote_env_from_history.yml](file:///Users/lokeshchhajer/Documents/Pipeline_using_GEMS/code/envs/memote_env_from_history.yml)): `memote 0.17.0`, `cobra 0.32.1`
  - `eq_env` ([eq_env_from_history.yml](file:///Users/lokeshchhajer/Documents/Pipeline_using_GEMS/code/envs/eq_env_from_history.yml)): `equilibrator-api 0.6.0` (cached Zenodo `compounds.sqlite`)
- **Docker containers (Stage 1):** `quast:5.3.0`, `checkm2:1.1.0`, `fastani:1.34`
- **External databases (SHA-256 verified):** `step45_verified_kinetics_109doi.xlsx` (`de73e8d6...`), ABRicate `VFDB` (`3fb69702...`, `35,165` translated proteins), `databases/checkm2/md5sums.txt`, `databases/gapseq_seq/md5sums.txt`

## Locked Solver & Stochasticity Settings
- **Random seed (Stages 9.4 LHS, 9.6 weights, 9.8 null, 9.11 `T3`):** `42` (`numpy.random.default_rng(42)`)
- **Default LP solver (Step `9.11+`):** `GLPK`, `presolve=True`, `timeout=30 s`, primal `X_i` bound tol `1e-4`, `|ΣX_i−1| ≤ 1e-3`, `e_diet` bal tol `1e-4`
- **Avoid `optlang.scipy` (`HiGHS`) in loops** on `5`-member `SteadyCom` models (rebuilds sparse matrix per iteration).

## Verify Integrity & Replay Commands
```bash
# 1. Verify raw inputs and Stage 03-09 checksums
(cd raw-data && shasum -a 256 -c SHA256SUMS.txt)
shasum -a 256 -c analysis/STAGE_03_TO_09_SHA256SUMS.txt

# 2. Replay Stage 9.10 & 9.11 (gem_carveme)
/Users/lokeshchhajer/.local/share/mamba/envs/gem_carveme/bin/python code/stage09/stage09_step10_resolve_all.py
/Users/lokeshchhajer/.local/share/mamba/envs/gem_carveme/bin/python code/stage09/stage09_step11_fix_abundances_and_timeouts.py
```
