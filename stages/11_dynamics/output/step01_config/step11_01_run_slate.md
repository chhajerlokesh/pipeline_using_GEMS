# Stage 11 — Step 11.1: Dynamic Run Configuration & Slate

- **Generated (UTC):** `2027-01-01T10:24:09Z` | **Config:** [stage11_config.json](../../input/stage11_config.json)
- **Total runs:** **`13`** (`10` active/benchmark/sub-consortia + `3` negative controls)
- **Reactor:** `V_liq = 1.0 L`, `V_gas = 0.5 L`, `kLa = 20 h⁻¹`, `X_0 = 0.10 gDW/L`, `Batch 0–120 h` (`Δt=1 h`), `CSTR 0–240 h` (`D=0.02 h⁻¹`, `Δt=2 h`)
- **Nominal feed:** `Prop=10, But=5, EtOH=10, Ac=5 mM` (**`3200 mgCOD/L` = `400 mmol e⁻/L`**) | **`AA/Vit = -0.005`** | **`GLPK(presolve=True, 30 s)`**

| Run ID | Consortium | Role | Mode | T (K) | Members | Feed | `e_diet` cap | Expected `CH₄` |
|---|---|---|---|---:|---|---|---:|---|
| `R01_DIET_02154` | `Pool_A_K5_02154` | `TOP_CHAMPION_DIET_9_11` | `DIET` | `308.15` | `dpr,gme,mac,mma,sfu` | `nominal` | `80.0` | `POSITIVE` |
| `R02_DIET_01536` | `Pool_A_K5_01536` | `TOP_CHAMPION_DIET_TIE` | `DIET` | `308.15` | `gme,mcj,mma,mvc,sfu` | `nominal` | `80.0` | `POSITIVE` |
| `R03_DIET_00615` | `Pool_A_K3_00615` | `TOP_ZERO_FLAG_DIET` | `DIET` | `308.15` | `gme,mma,sfu` | `nominal` | `80.0` | `POSITIVE` |
| `R04_POOLB_00007` | `Pool_B_K4_00007` | `TOP_THERMOPHILIC_POOL_B` | `MIET` | `328.15` | `metz,mth,mthr,pth` | `nominal` | `0.0` | `POSITIVE` |
| `R05_MIET_01532` | `Pool_A_K5_01532` | `BEST_MIET_BENCHMARK_0FLAG` | `MIET` | `308.15` | `gme,mcj,mfi,mma,sfu` | `nominal` | `0.0` | `POSITIVE` |
| `R06_MIET_01147` | `Pool_A_K5_01147` | `RAW_TOP1_MIET_BENCHMARK` | `MIET` | `308.15` | `dpr,gme,mfi,mma,mvc` | `nominal` | `0.0` | `POSITIVE` |
| `R07_SUB_01955` | `Pool_A_K4_01955` | `SUB_CONSORTIUM_02154_MINUS_MAC` | `DIET` | `308.15` | `dpr,gme,mma,sfu` | `nominal` | `80.0` | `POSITIVE` |
| `R08_CTRL_2M_DIET` | `Pool_A_K2_00010` | `CTRL_2M_DIET_LIT` | `DIET` | `308.15` | `gme,mba` | `nominal` | `80.0` | `POSITIVE` |
| `R09_CTRL_2M_MIET` | `Pool_A_K2_00037` | `CTRL_2M_MIET_LIT` | `MIET` | `308.15` | `mhu,sfu` | `nominal` | `0.0` | `POSITIVE` |
| `R10_CTRL_2M_POOLB` | `Pool_B_K2_00001` | `CTRL_2M_POOLB_LIT` | `MIET` | `328.15` | `mth,pth` | `nominal` | `0.0` | `POSITIVE` |
| `R11_CTRL_DONOR_SFU` | `SOLO_sfu` | `NEG_CTRL_DONOR_ONLY` | `MIET` | `308.15` | `sfu` | `vfa_etoh_only` | `0.0` | `ZERO` |
| `R12_CTRL_DONOR_GME` | `SOLO_gme` | `NEG_CTRL_DONOR_ONLY` | `DIET` | `308.15` | `gme` | `vfa_etoh_only` | `0.0` | `ZERO` |
| `R13_CTRL_METH_ONLY` | `METH_mbg_mhu` | `NEG_CTRL_METH_ONLY_VFA` | `MIET` | `308.15` | `mbg,mhu` | `vfa_etoh_only` | `0.0` | `ZERO` |
