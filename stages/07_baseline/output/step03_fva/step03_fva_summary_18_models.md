# Stage 7 — Step 7.3: Flux Variability Analysis (`FVA`, `0.95` Full-Genome + `0.90` Key Exchanges)

- **Generated (UTC):** `2026-12-31T19:20:59Z` | **Solver:** `GLPK` warm-start (`presolve=False`, `timeout=3s`, `±999999` clamped to `±1000` in memory) | **`loopless=None`** *(Gate 1 already verified `0` real EGCs across `18/18`! Full MILP `loopless` & `Step 7.3b pyTFA + eQuilibrator 3.0` [`ΔG′ < 0`] are queued for **Stage 8.4** since `pytfa`/`equilibrator_api` are not yet installed.)*
- **Per-strain full-genome FVA:** `stages/07_baseline/output/step03_fva/{code}_fva_95.tsv` | **Key exchange `0.95` vs `0.90`:** `step03_fva_key_exchanges_18.tsv`

| Code | Total Rxns | Active Fixed | Blocked | Variable (`0.95`) | Unbounded (`≥999`) | Time |
|---|---:|---:|---:|---:|---:|---:|
| `dpr` | `1859` | `48` | `840` | `971` | `181` | `14.3s` |
| `gme` | `1287` | `88` | `532` | `667` | `31` | `98.5s` |
| `gsu` | `1783` | `61` | `781` | `941` | `155` | `13.1s` |
| `mac` | `827` | `56` | `280` | `491` | `42` | `3.8s` |
| `mba` | `818` | `47` | `281` | `490` | `41` | `3.5s` |
| `mbg` | `1158` | `65` | `470` | `623` | `68` | `5.5s` |
| `mcj` | `1063` | `65` | `435` | `563` | `62` | `4.9s` |
| `metz` | `980` | `43` | `409` | `528` | `52` | `4.3s` |
| `mfi` | `1115` | `39` | `484` | `592` | `60` | `5.2s` |
| `mhu` | `1137` | `38` | `467` | `632` | `58` | `5.4s` |
| `mma` | `1190` | `43` | `495` | `652` | `84` | `5.9s` |
| `mth` | `619` | `127` | `83` | `409` | `31` | `2.3s` |
| `mthr` | `1172` | `38` | `482` | `652` | `82` | `5.8s` |
| `mvc` | `1198` | `43` | `497` | `658` | `82` | `5.8s` |
| `pth` | `1669` | `105` | `724` | `840` | `102` | `12.0s` |
| `sat` | `1601` | `46` | `711` | `844` | `106` | `10.9s` |
| `sfu` | `1949` | `50` | `859` | `1040` | `164` | `15.9s` |
| `swo` | `1506` | `93` | `649` | `764` | `103` | `10.3s` |
