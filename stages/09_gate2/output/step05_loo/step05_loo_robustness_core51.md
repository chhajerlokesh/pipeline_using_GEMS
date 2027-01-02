# Stage 9 — Step 9.5: Leave-One-Out (LOO) Knockouts & Robustness `R` (`core51`)

- **Generated (UTC):** `2027-01-01T06:49:58Z` | **Elapsed:** `186.3 s` | **Total knockout rows:** **`200`**
- **Exact `R` (PDF p. 17):** mean over members of `min(1.0, CH₄(−i) / CH₄(intact))` (`1.0` = fully redundant; `0.0` = complete collapse on knockout).
- **`Pool_A_K5_02155` `MIET` re-check (`15 s` timeout):** `INFEASIBLE`, **`μ* = 0.00000 h⁻¹`**, **`CH₄ = 0.0000`** (also hit `15 s` GLPK stiffness/infeasibility — treat `02155` as `DIET`-favored!).

## Top 15 by Robustness `R`
| ID | Mode | Size | Members | `μ*` | `CH₄` | `R` (0–1) | Min Ret. | SPOFs |
|---|---|---:|---|---:|---:|---:|---:|---|
| `Pool_A_K5_01502` | `MIET` | 5 | `gme,mac,mfi,mvc,sfu` | `0.11140` | `6.5715` | **`0.9157`** | `0.7761` | `none` |
| `Pool_A_K5_01110` | `MIET` | 5 | `dpr,gme,mac,mfi,mvc` | `0.11121` | `6.5742` | **`0.9135`** | `0.7758` | `none` |
| `Pool_A_K5_01125` | `MIET` | 5 | `dpr,gme,mba,mfi,mvc` | `0.11111` | `6.5702` | **`0.9131`** | `0.7756` | `none` |
| `Pool_A_K5_01109` | `MIET` | 5 | `dpr,gme,mac,mfi,mma` | `0.11155` | `6.6680` | **`0.9129`** | `0.7736` | `none` |
| `Pool_A_K5_01539` | `MIET` | 5 | `gme,mfi,mma,mvc,sfu` | `0.11160` | `6.6663` | **`0.9097`** | `0.7718` | `none` |
| `Pool_A_K5_01147` | `MIET` | 5 | `dpr,gme,mfi,mma,mvc` | `0.11160` | `6.6610` | **`0.9079`** | `0.7724` | `none` |
| `Pool_A_K5_01532` | `MIET` | 5 | `gme,mcj,mfi,mma,sfu` | `0.11160` | `6.7175` | **`0.9078`** | `0.7640` | `none` |
| `Pool_A_K5_01533` | `MIET` | 5 | `gme,mcj,mfi,mvc,sfu` | `0.11160` | `6.7022` | **`0.9052`** | `0.7644` | `none` |
| `Pool_A_K5_01141` | `MIET` | 5 | `dpr,gme,mcj,mfi,mvc` | `0.11160` | `6.6953` | **`0.9041`** | `0.7652` | `none` |
| `Pool_A_K4_00893` | `MIET` | 4 | `gme,mfi,mvc,sfu` | `0.11160` | `6.5623` | **`0.8933`** | `0.7737` | `none` |
| `Pool_A_K5_01536` | `DIET` | 5 | `gme,mcj,mma,mvc,sfu` | `0.11160` | `6.8449` | **`0.8931`** | `0.4872` | `gme` |
| `Pool_A_K4_00892` | `MIET` | 4 | `gme,mfi,mma,sfu` | `0.11160` | `6.6816` | **`0.8868`** | `0.7705` | `none` |
| `Pool_A_K5_01505` | `DIET` | 5 | `gme,mac,mma,mvc,sfu` | `0.11160` | `6.7340` | **`0.8807`** | `0.4430` | `gme` |
| `Pool_A_K5_02155` | `DIET` | 5 | `dpr,gme,mac,mvc,sfu` | `0.11160` | `6.6893` | **`0.8746`** | `0.3866` | `gme` |
| `Pool_A_K4_00896` | `DIET` | 4 | `gme,mma,mvc,sfu` | `0.11160` | `6.7396` | **`0.8477`** | `0.4407` | `gme` |
