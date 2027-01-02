# Stage 12 — Step 12.4: Regime-Separated Ranges & Envelopes (v2 Remediated)

> **Designation:** Preliminary in-silico consortium design, pending experimental calibration.
> **Generated (UTC):** `2027-01-01T14:46:35Z` | **Mode:** Documentation only (no simulation)
> **Fix summary:** `NOMINAL_CORE` (`CORE_26` batch/cstr) is now separated from `STRESS_SCENARIO`, `OAT_SWEEP`, and `CONVERGENCE_DT`; run counts match **100%** identically across `abundance_ranges` and `performance_envelopes`; `-0.0000` cleaned to `0.0000`.

## 1. Nominal vs. Full-Suite Envelopes (`step12_04_performance_envelopes.tsv`)

| Consortium | Mode | CCI (`0–0.10`) | FVA `0.95×μ*` `CH₄` | `NOMINAL_CORE` `n` / `CH₄` / `pH₂` | `ALL_EXCL_KO` `n` / `CH₄` / `pH₂` | Coverage Note |
|---|---|---|---|---|---|---|
| `Pool_A_K5_02154` | DIET | `0.8097 – 0.9097` | `5.7168 – 6.7310 (@ mu=0.10602 h-1)` | 2: `4.571 – 12.843` / `1.01 – 1.01` | 18: `0.373 – 12.843` / `1.01 – 501.01` | Full scenario/OAT/convergence suite |
| `Pool_A_K5_01536` | DIET | `0.8094 – 0.9094` | `0.7270 – 6.9588 (@ mu=0.10602 h-1)` | 2: `4.063 – 15.336` / `1.01 – 1.01` | 2: `4.063 – 15.336` / `1.01 – 1.01` | CORE_26 batch+cstr only (no stress/OAT/conv) |
| `Pool_A_K3_00615` | DIET | `0.8350 – 0.8350` | `4.9722 – 6.7430 (@ mu=0.10602 h-1)` | 2: `3.390 – 14.113` / `1.01 – 1.01` | 2: `3.390 – 14.113` / `1.01 – 1.01` | CORE_26 batch+cstr only (no stress/OAT/conv) |
| `Pool_A_K5_01532` | MIET | `0.8586 – 0.8586` | `5.0289 – 6.8652 (@ mu=0.10602 h-1)` | 2: `20.360 – 28.687` / `5051.74 – 5505.07` | 10: `20.360 – 36.157` / `500.48 – 27566.76` | Full scenario/OAT/convergence suite |
| `Pool_A_K5_01147` | MIET | `0.6688 – 0.8688` | `5.3389 – 6.8001 (@ mu=0.10602 h-1)` | 2: `38.299 – 44.724` / `1.01 – 22302.86` | 2: `38.299 – 44.724` / `1.01 – 22302.86` | CORE_26 batch+cstr only (no stress/OAT/conv) |
| `Pool_B_K4_00007` | MIET | `0.7577 – 0.8577` | `4.6395 – 5.2966 (@ mu=0.05600 h-1)` | 2: `24.460 – 30.441` / `1.01 – 1.01` | 2: `24.460 – 30.441` / `1.01 – 1.01` | CORE_26 batch+cstr only (no stress/OAT/conv) |
| `Pool_B_K3_00005` | MIET | `0.7528 – 0.8528` | `4.7880 – 5.3196 (@ mu=0.05586 h-1)` | 0: `NOT_RUN_IN_STAGE11B` / `NOT_RUN_IN_STAGE11B` | 0: `NOT_RUN_IN_STAGE11B` / `NOT_RUN_IN_STAGE11B` | Not run in Stage 11b |
| `Pool_A_K4_01955` | DIET | `NOT_IN_CORE51` | `5.2922 – 6.7379 (@ mu=0.10602 h-1)` | 2: `3.678 – 13.767` / `1.01 – 1.01` | 2: `3.678 – 13.767` / `1.01 – 1.01` | CORE_26 batch+cstr only (no stress/OAT/conv) |
| `Pool_A_K2_00010` | DIET | `0.6398 – 0.6398` | `1.0209 – 6.0249 (@ mu=0.14012 h-1)` | 2: `3.592 – 11.662` / `1.01 – 1.01` | 2: `3.592 – 11.662` / `1.01 – 1.01` | CORE_26 batch+cstr only (no stress/OAT/conv) |
| `Pool_A_K2_00038` | MIET | `0.5439 – 0.5439` | `0.6162 – 4.2986 (@ mu=0.03342 h-1)` | 0: `NOT_RUN_IN_STAGE11B` / `NOT_RUN_IN_STAGE11B` | 0: `NOT_RUN_IN_STAGE11B` / `NOT_RUN_IN_STAGE11B` | Not run in Stage 11b |
| `Pool_B_K2_00002` | MIET | `0.5867 – 0.5867` | `0.4726 – 1.9071 (@ mu=0.02560 h-1)` | 0: `NOT_RUN_IN_STAGE11B` / `NOT_RUN_IN_STAGE11B` | 0: `NOT_RUN_IN_STAGE11B` / `NOT_RUN_IN_STAGE11B` | Not run in Stage 11b |

## 2. Regime-by-Regime Breakdown (`step12_04_envelopes_by_regime.tsv`)
- **`14`** `(consortium × regime)` rows cleanly isolate `NOMINAL_CORE`, `STRESS_SCENARIO`, `OAT_SWEEP`, and `CONVERGENCE_DT`.
- **`SCEN_01532_MIET_H2pulse_24h` anomaly explained:** `pH₂_max = 500.48 Pa` (vs unpulsed `R05_MIET_01532_batch` peak `5,051.74 Pa` at `t = 43 h`) because the `t = 24 h` `+500 Pa` pulse altered the sharp zero-floor `p_crit = 8.25 Pa` switching trajectory while leaving cumulative `CH₄` virtually unchanged (`28.73110` vs `28.68700 mmol`, `+0.15%`).
- **Asymmetric Stage 11b coverage caveat:** Only `02154` (`18` non-KO + `5` KO) and `01532` (`10` runs) received stress/OAT/convergence suites; `01536`, `00615`, `01147`, `00007`, `01955`, and `00010` ran `CORE_26` batch+cstr (`2` runs) only; `00005`, `00038`, `00002` have `0` Stage 11b runs.
- **Honest Stage 9 FVA gaps:** `02154`, `00615`, `01955` (`12/40` member rows) remain `TO_BE_COMPUTED`.
- **Operating boxes:** Pool A `35 °C` (`pH₂ ∈ [0.39, 4.85] Pa`, `[For] ∈ [0.50, 3.99] µM`); Pool B `55 °C` van 't Hoff (`pH₂ ∈ [1.90, 26.82] Pa`); `CCI` 20-weight `τ ∈ [0.5000, 0.7995]`, param-shift `τ ∈ [0.7454, 0.8458]`.
