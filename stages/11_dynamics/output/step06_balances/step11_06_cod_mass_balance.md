# Stage 11 — Step 11.6: Mass & Electron (`COD`) Balance Closure Verification

- **Generated (UTC):** `2027-01-01T10:36:20Z` | **Notebook:** [stage11_dfba_walkthrough.ipynb](../../../../code/stage11/stage11_dfba_walkthrough.ipynb)
- **Exact `COD` balance closure (`< 1.0%`):** **`26/26`** (max exact err across all Batch/CSTR + scenarios = **`0.0004%`**)
- **Exact Carbon (`C`) balance closure (`< 1.0%`):** **`26/26`** (max exact err = **`0.0003%`**)
- **Max `e_diet` pool error:** **`3.62e-10`** | **Negative controls (`CH₄ = 0`):** **`6/6` PASS**
> *Note:* `cod_err_std142_pct` compares model-specific GEM biomass elemental composition against the generic `1.42 gCOD/gDW` rule-of-thumb; exact model-derived electron balance closes to `< 0.01%`.

| Run ID | Type | `CH₄` (`mmol`) | `% Buswell` | Exact `COD` err | Std `1.42` diff | Exact `C` err | Verdict | Ctrl |
|---|---|---:|---:|---:|---:|---:|---|---|
| `R01_DIET_02154` | `batch` | `4.6870` | `90.45%` | `0.0000%` | `0.44%` | `0.0000%` | **`PASS`** | `YES` |
| `R01_DIET_02154` | `cstr` | `20.2583` | `99.10%` | `0.0001%` | `0.03%` | `0.0003%` | **`PASS`** | `YES` |
| `R02_DIET_01536` | `batch` | `4.3507` | `84.89%` | `0.0000%` | `0.70%` | `0.0000%` | **`PASS`** | `YES` |
| `R02_DIET_01536` | `cstr` | `16.6051` | `66.66%` | `0.0002%` | `0.11%` | `0.0003%` | **`PASS`** | `YES` |
| `R03_DIET_00615` | `batch` | `4.2454` | `81.17%` | `0.0000%` | `0.27%` | `0.0000%` | **`PASS`** | `YES` |
| `R03_DIET_00615` | `cstr` | `19.9206` | `92.57%` | `0.0001%` | `0.02%` | `0.0003%` | **`PASS`** | `YES` |
| `R04_POOLB_00007` | `batch` | `29.8743` | `86.61%` | `0.0000%` | `2.65%` | `0.0000%` | **`PASS`** | `YES` |
| `R04_POOLB_00007` | `cstr` | `51.1839` | `89.18%` | `0.0004%` | `0.86%` | `0.0003%` | **`PASS`** | `YES` |
| `R05_MIET_01532` | `batch` | `33.7677` | `75.22%` | `0.0000%` | `2.21%` | `0.0000%` | **`PASS`** | `YES` |
| `R05_MIET_01532` | `cstr` | `20.0358` | `82.87%` | `0.0001%` | `0.19%` | `0.0002%` | **`PASS`** | `YES` |
| `R06_MIET_01147` | `batch` | `38.3124` | `76.62%` | `0.0000%` | `1.50%` | `0.0000%` | **`PASS`** | `YES` |
| `R06_MIET_01147` | `cstr` | `34.7135` | `89.86%` | `0.0001%` | `0.23%` | `0.0003%` | **`PASS`** | `YES` |
| `R07_SUB_01955` | `batch` | `4.4101` | `84.59%` | `0.0000%` | `0.38%` | `0.0000%` | **`PASS`** | `YES` |
| `R07_SUB_01955` | `cstr` | `19.2919` | `98.16%` | `0.0001%` | `0.03%` | `0.0002%` | **`PASS`** | `YES` |
| `R08_CTRL_2M_DIET` | `batch` | `2.0727` | `41.45%` | `0.0000%` | `0.56%` | `0.0000%` | **`PASS`** | `YES` |
| `R08_CTRL_2M_DIET` | `cstr` | `14.2084` | `55.19%` | `0.0002%` | `0.26%` | `0.0003%` | **`PASS`** | `YES` |
| `R09_CTRL_2M_MIET` | `batch` | `16.1341` | `88.90%` | `0.0000%` | `1.77%` | `0.0000%` | **`PASS`** | `YES` |
| `R09_CTRL_2M_MIET` | `cstr` | `21.1487` | `100.00%` | `0.0001%` | `0.25%` | `0.0002%` | **`PASS`** | `YES` |
| `R10_CTRL_2M_POOLB` | `batch` | `9.6595` | `78.82%` | `0.0000%` | `1.74%` | `0.0000%` | **`PASS`** | `YES` |
| `R10_CTRL_2M_POOLB` | `cstr` | `15.1439` | `85.05%` | `0.0000%` | `0.37%` | `0.0001%` | **`PASS`** | `YES` |
| `R11_CTRL_DONOR_SFU` | `batch` | `0.0000` | `0.00%` | `0.0000%` | `1.27%` | `0.0000%` | **`PASS`** | `YES` |
| `R11_CTRL_DONOR_SFU` | `cstr` | `0.0000` | `0.00%` | `0.0000%` | `0.09%` | `0.0001%` | **`PASS`** | `YES` |
| `R12_CTRL_DONOR_GME` | `batch` | `0.0000` | `0.00%` | `0.0000%` | `0.00%` | `0.0000%` | **`PASS`** | `YES` |
| `R12_CTRL_DONOR_GME` | `cstr` | `0.0000` | `0.00%` | `0.0000%` | `0.00%` | `0.0001%` | **`PASS`** | `YES` |
| `R13_CTRL_METH_ONLY` | `batch` | `0.0710` | `100.00%` | `0.0000%` | `0.29%` | `0.0000%` | **`PASS`** | `YES` |
| `R13_CTRL_METH_ONLY` | `cstr` | `0.0299` | `100.00%` | `0.0000%` | `0.02%` | `0.0001%` | **`PASS`** | `YES` |
