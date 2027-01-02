# Stage 9 — Step 9.11: Negative-Abundance Fix & Timeout-vs-Infeasibility Classification

- **Generated (UTC):** `2027-01-01T08:25:53Z` | **Elapsed:** `406.7 s`
- **Solver upgraded:** `GLPK(presolve=True, timeout=30 s)` + hard primal validator (`0.0499 ≤ X_i ≤ 1.0001`, `|ΣX_i - 1| ≤ 1e-2`, `e_bal ≤ 1e-4`)
- **Prior `step01..10` snapshots:** preserved untouched. Stage 3 untouched per user.

## Issue 1 — Negative & Floor-Violating Abundances (`step11_negative_abundance_audit.tsv`)
- **Before (`step03_tier_a_all_3075.tsv`):** **`14` strictly negative (`< 0`, worst `Pool_A_K4_00700 MIET` `mma:-1.339, mvc:2.025`)**, **`25` total floor violations (`< 0.0499`)**; `0` in `core51`.
- **After (`step11_tier_a_all_3075_validated.tsv`):** **`0` negative rows**, **`0` bound violations**! Re-solve status breakdown across the `25` rows: `{'FEASIBLE': 25}`.
- **FVA schema split:** `step11_abundance_windows_fractions_only.tsv` (`198` rows, strictly `0 ≤ X_min ≤ X_max ≤ 1.0`) and `step11_ch4_flux_windows.tsv` (`48` rows, `unit=mmol_gDW_h`).

## Issue 2 — Solver Timeout vs. Proven Infeasibility (`step11_timeout_vs_infeasible_audit.tsv`)
- **Stage 9 Tier A (`132` old `INFEASIBLE` rows):** `{'OPTIMAL': 112, 'OPTIMAL_BISECT_UNCERTAIN_UPPER': 13, 'TIME_LIMIT': 7}` (**`125` recovered as `FEASIBLE`**!)
- **Stage 9 LOO (`6` old `INFEASIBLE` rows):** `{'OPTIMAL': 3, 'INFEASIBLE': 3}` (**`3` recovered as `FEASIBLE`**!)
- **Stage 8.6 DIET pairs (`11` old `INFEASIBLE` pairs):** `{'OPTIMAL': 1, 'INFEASIBLE': 10}` (**`1` recovered as `FEASIBLE`**!)

## Impact on `TOP20`, `T1`, and `T3`
- `TOP20 Pool A MIET` symmetric diff vs v1 `core51`: **`0`** (`[]`)
- `TOP20 Pool A DIET` symmetric diff vs v1 `core51`: **`4`** (`[('Pool_A_K3_00559', 'DIET'), ('Pool_A_K4_01955', 'DIET'), ('Pool_A_K5_02154', 'DIET'), ('Pool_A_K5_02161', 'DIET')]`)
- Repaired `T1`/`T3` checks (`step11_recomputed_t1_t3_check.tsv`):
  - `T1_REPAIRED` `sfu+mhu (propionate, MIET)`: `rank 28/45 (62.2%)` → **`FAIL`**
  - `T1_REPAIRED` `swo+mhu (butyrate, MIET)`: `rank 40/45 (88.9%)` → **`FAIL`**
  - `T1_REPAIRED` `pth+mth (Pool B 55C, MIET)`: `rank 3/3 (100.0%)` → **`FAIL`**
  - `T1_REPAIRED` `gme+mba (ethanol, DIET)`: `rank 5/12 (41.7%)` → **`FAIL`**
  - `T3_REPAIRED` `Pool_A_MIET_K2`: `top=0.8215 vs p95=0.7423 (n_pop=45)` → **`PASS`**
  - `T3_REPAIRED` `Pool_A_MIET_K3`: `top=0.8171 vs p95=0.7904 (n_pop=285)` → **`PASS`**
  - `T3_REPAIRED` `Pool_A_MIET_K4`: `top=0.8265 vs p95=0.7843 (n_pop=913)` → **`PASS`**
  - `T3_REPAIRED` `Pool_A_MIET_K5`: `top=0.8337 vs p95=0.7665 (n_pop=1398)` → **`PASS`**
  - `T3_REPAIRED` `Pool_A_DIET_K2`: `top=0.8693 vs p95=0.8693 (n_pop=12)` → **`TIE_FINITE_SAMPLE`**
  - `T3_REPAIRED` `Pool_A_DIET_K3`: `top=0.8887 vs p95=0.8882 (n_pop=66)` → **`PASS`**
  - `T3_REPAIRED` `Pool_A_DIET_K4`: `top=0.8911 vs p95=0.8867 (n_pop=159)` → **`PASS`**
  - `T3_REPAIRED` `Pool_A_DIET_K5`: `top=0.8929 vs p95=0.8885 (n_pop=183)` → **`PASS`**

## LOO `R` & `CCI` Impact of Recovering `dpr,gme,mma,sfu` (`CH₄ = 6.5891`)
See [step11_loo_corrected_cci.tsv](step11_loo_corrected_cci.tsv):
- **`Pool_A_K5_02154` (`dpr,gme,mac,mma,sfu` `DIET`, `−mac`):** `R: 0.7037 → 0.9037`, **`CCI: 0.8697 → 0.9097`** (`0` SPOFs; virtual `#1` raw `DIET` tie with `01536` `0.9094`! `-0.05`/flag: `0.8597` vs `0.8594`).
- **`Pool_A_K5_02169` (`dpr,gme,mcj,mma,sfu` `DIET`, `−mcj`):** `R: 0.6298 → 0.8221`, **`CCI: 0.8572 → 0.8957`** (`mcj` no longer a SPOF).
- **`Pool_A_K5_02176` (`dpr,gme,mma,mvc,sfu` `DIET`, `−mvc`):** `R: 0.6724 → 0.8681`, **`CCI: 0.8613 → 0.9004`** (`mvc` no longer a SPOF).
- All 5 prior champions (`01536`, `00615`, `01147`, `01532`, `00007`) are bound-verified (`min_X ≥ 0.0500`, `sum_X = 0.9990–1.0010`).
