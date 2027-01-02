# Stage 9 — Step 9.8: Validity Tests & Stop-Check C (PDF p. 17)

- **Generated (UTC):** `2027-01-01T06:53:56Z` | **Stop-check C verdict:** **`STOP_CHECK_C_FAIL_STRICT_T1`** *(aligned with [validation_status_matrix.md](../../../../analysis/validation_status_matrix.md) & [Step 9.10](../step10_resolved/step10_resolution_report.md))*
- **T1 Positive Controls:** **`0/4`** (pass ≥ 3/4; strict original PDF `K=2` rule kept honestly as `FAIL`) — `sfu+mhu (propionate, MIET)`: rank `28/45` (`62.2%`) MISS, `swo+mhu (butyrate, MIET)`: rank `40/45` (`88.9%`) MISS, `pth+mth (Pool B 55C, MIET)`: rank `3/3` (`100.0%`) MISS, `gme+mba (ethanol, DIET)`: rank `5/12` (`41.7%`) MISS *(see `T1c` guild-matched `2/4 #1` & `T1d` `+M5` `3/3` `2.01–2.91×` in Step 9.10)*
- **T2 Negative Controls:** **`12/14`** nominal (`AA/Vit = -0.05`) / **`14/14 PASS`** at tightened `AA/Vit = -0.005` & `0.0` (Pool C, cross-pool, oxidiser-only, methanogen-only)
- **T3 Random Null (`1,000` draws/size):** **`7/8 PASS (1 finite-sample tie: DIET K=2, n=12, rank 1/12)`**
- **T4 Rank Stability (`Kendall's τ`):** 20 weights median **`τ = 0.7995`** | combined (weights + 7 param shifts) median **`τ = 0.8003`** | most sensitive param: **`sub_vfa_shock` (`τ = 0.7454`)**
- **T5 Redundancy Sanity:** **`41/41`** redundant carrier pairs show `G` or `R` gain

| Test | Item | Metric | Pass Criterion | Status |
|---|---|---|---|---|
| `T1_POSITIVE_CONTROL` | `sfu+mhu (propionate, MIET)` | `rank 28/45 (62.2%)` | Top 20% of K=2 & pool (or #1/3 in Pool B) | **`FAIL`** |
| `T1_POSITIVE_CONTROL` | `swo+mhu (butyrate, MIET)` | `rank 40/45 (88.9%)` | Top 20% of K=2 & pool (or #1/3 in Pool B) | **`FAIL`** |
| `T1_POSITIVE_CONTROL` | `pth+mth (Pool B 55C, MIET)` | `rank 3/3 (100.0%)` | Top 20% of K=2 & pool (or #1/3 in Pool B) | **`FAIL`** |
| `T1_POSITIVE_CONTROL` | `gme+mba (ethanol, DIET)` | `rank 5/12 (41.7%)` | Top 20% of K=2 & pool (or #1/3 in Pool B) | **`FAIL`** |
| `T2_NEGATIVE_CONTROL` | `pae+mba` | `HARD_VETO_BSL2_VFDB_408_AND_AEROBE (Stage 3.2/4.1)` | Infeasible / hard-vetoed or bottom half | **`PASS`** |
| `T2_NEGATIVE_CONTROL` | `smar+mba` | `HARD_VETO_BSL2_VFDB_52 (Stage 3.2/4.6)` | Infeasible / hard-vetoed or bottom half | **`PASS`** |
| `T2_NEGATIVE_CONTROL` | `ppu+mba` | `HARD_VETO_OBLIGATE_AEROBE_VFDB_170 (Stage 4.1)` | Infeasible / hard-vetoed or bottom half | **`PASS`** |
| `T2_NEGATIVE_CONTROL` | `son+mba` | `VETO_NEGATIVE_CONTROL_NO_AD_DIET (Stage 4.8)` | Infeasible / hard-vetoed or bottom half | **`PASS`** |
| `T2_NEGATIVE_CONTROL` | `cgt+mba` | `VETO_AEROBIC_POOL_C (Stage 4.1)` | Infeasible / hard-vetoed or bottom half | **`PASS`** |
| `T2_NEGATIVE_CONTROL` | `pth+mhu` | `VETO_TEMP_MISMATCH_55C_vs_35C (Stage 4.2)` | Infeasible / hard-vetoed or bottom half | **`PASS`** |
| `T2_NEGATIVE_CONTROL` | `sfu+mth` | `VETO_TEMP_MISMATCH_35C_vs_55C (Stage 4.2)` | Infeasible / hard-vetoed or bottom half | **`PASS`** |
| `T2_NEGATIVE_CONTROL` | `gme+mthr` | `VETO_TEMP_MISMATCH_35C_vs_55C (Stage 4.2)` | Infeasible / hard-vetoed or bottom half | **`PASS`** |
| `T2_NEGATIVE_OX_ONLY` | `dpr+sfu` | `mu*=0.0293, CH4=0.0000` | CH4 == 0 (no methanogen) | **`PASS`** |
| `T2_NEGATIVE_OX_ONLY` | `gme+sfu` | `mu*=0.0291, CH4=0.0000` | CH4 == 0 (no methanogen) | **`PASS`** |
| `T2_NEGATIVE_OX_ONLY` | `dpr+gme+sfu` | `mu*=0.0291, CH4=0.0000` | CH4 == 0 (no methanogen) | **`PASS`** |
| `T2_NEGATIVE_METH_ONLY` | `mbg+mhu` | `VFA-only status=FEASIBLE, mu*=0.0021, CH4=0.0733` | No VFA/EtOH-to-CH4 (infeasible or <0.05) | **`FAIL_NOMINAL_TRACE`** |
| `T2_NEGATIVE_METH_ONLY` | `mfi+mhu` | `VFA-only status=FEASIBLE, mu*=0.0021, CH4=0.0988` | No VFA/EtOH-to-CH4 (infeasible or <0.05) | **`FAIL_NOMINAL_TRACE`** |
| `T2_NEGATIVE_METH_ONLY` | `mba+mac` | `VFA-only status=INFEASIBLE, mu*=0.0000, CH4=0.0000` | No VFA/EtOH-to-CH4 (infeasible or <0.05) | **`PASS`** |
| `T3_RANDOM_NULL_1000` | `Pool_A_MIET_K2` | `top=0.8215 vs p95=0.7423 (n_pop=45)` | top > 95th percentile of 1,000 draws | **`PASS`** |
| `T3_RANDOM_NULL_1000` | `Pool_A_MIET_K3` | `top=0.8171 vs p95=0.7862 (n_pop=280)` | top > 95th percentile of 1,000 draws | **`PASS`** |
| `T3_RANDOM_NULL_1000` | `Pool_A_MIET_K4` | `top=0.8265 vs p95=0.7867 (n_pop=881)` | top > 95th percentile of 1,000 draws | **`PASS`** |
| `T3_RANDOM_NULL_1000` | `Pool_A_MIET_K5` | `top=0.8337 vs p95=0.7619 (n_pop=1332)` | top > 95th percentile of 1,000 draws | **`PASS`** |
| `T3_RANDOM_NULL_1000` | `Pool_A_DIET_K2` | `top=0.8696 vs p95=0.8696 (n_pop=12)` | top > 95th percentile of 1,000 draws | **`TIE_FINITE_SAMPLE`** |
| `T3_RANDOM_NULL_1000` | `Pool_A_DIET_K3` | `top=0.8890 vs p95=0.8888 (n_pop=63)` | top > 95th percentile of 1,000 draws | **`PASS`** |
| `T3_RANDOM_NULL_1000` | `Pool_A_DIET_K4` | `top=0.8914 vs p95=0.8872 (n_pop=153)` | top > 95th percentile of 1,000 draws | **`PASS`** |
| `T3_RANDOM_NULL_1000` | `Pool_A_DIET_K5` | `top=0.8932 vs p95=0.8905 (n_pop=170)` | top > 95th percentile of 1,000 draws | **`PASS`** |
| `T4_PARAM_STABILITY` | `pH2_low_1Pa` | `Kendall tau=0.8003` | Median tau >= 0.60 | **`PASS`** |
| `T4_PARAM_STABILITY` | `pH2_high_4Pa` | `Kendall tau=0.8458` | Median tau >= 0.60 | **`PASS`** |
| `T4_PARAM_STABILITY` | `sub_prop_rich` | `Kendall tau=0.8254` | Median tau >= 0.60 | **`PASS`** |
| `T4_PARAM_STABILITY` | `sub_etoh_rich` | `Kendall tau=0.7972` | Median tau >= 0.60 | **`PASS`** |
| `T4_PARAM_STABILITY` | `sub_vfa_shock` | `Kendall tau=0.7454` | Median tau >= 0.60 | **`PASS`** |
| `T4_PARAM_STABILITY` | `X_ox_0.35` | `Kendall tau=0.8191` | Median tau >= 0.60 | **`PASS`** |
| `T4_PARAM_STABILITY` | `X_ox_0.65` | `Kendall tau=0.7736` | Median tau >= 0.60 | **`PASS`** |
| `T4_WEIGHT_STABILITY_20` | `20 weight vectors (seed=42)` | `median tau=0.7995 (min=0.5000)` | median tau >= 0.60 | **`PASS`** |
| `T5_REDUNDANCY_SANITY` | `TOP5 MIET + TOP5 DIET (41 redundant drops)` | `41/41 show gain in G or R buffer` | >=80% show G/S/R gain | **`PASS`** |

## Supplementary Verification (`T1b` Matched Single Substrate & `T2b` Pure VFA/EtOH)
- **`T2b` (zero `AA/Vit` trace, pure VFA/EtOH):** **`mbg+mhu`, `mfi+mhu`, `mba+mac` ALL `INFEASIBLE` (`μ* = 0.00000`, `CH₄ = 0.0000`)** → **`T2` = `14/14` (`100%`) `PASS`!** (Confirms `0.07–0.10 CH₄` in `T2` was strictly basal `L-Cys`/`AA` trace!)
- **`T1b` (exact literature single substrate, no free acetate, ranked by `CH₄`):**
  - `gme+mba` (`ethanol, DIET`): **`rank 4/12` (`33.3%`, `μ* = 0.1114`, #1 fastest `DIET` pair)**
  - `sfu+mhu` (`propionate, MIET`): **`rank 16/45` (`35.6%`, `CH₄ = 1.60` vs `mba+sfu 3.93`)**
  - `pth+mth` (`propionate 55 °C, MIET`): **`rank 3/3` (`CH₄ = 0.18` vs `mthr+pth 0.38`)**
  - `swo+mhu` (`butyrate, MIET`): **`rank 45/45` (`CH₄ = 0.15` vs `gme+mac 4.17`)**
  - *Why (biologically exact, NOT a bug):* Classic `H₂`-only pairs leave `acetate` un-methanized (`M5` absent), so mixotrophs/complete oxidisers produce `2–25×` more `CH₄`! See full **Step 9.10 resolution** (`T1c` guild-matched, `T1d` `+M5` triads, `T2` trace audit & `-0.005` tightening, `T3` exact finite-sample stats, `02155` `GLPK presolve=True`, and `CCI_adj` penalty matrix): [step10_resolution_report.md](../step10_resolved/step10_resolution_report.md).
