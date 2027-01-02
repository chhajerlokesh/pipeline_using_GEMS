# Stage 8 — Step 8.4: `eQuilibrator 3.0` `ΔG′` per Proposed Exchange (`MIET` & `DIET`, `35 °C` & `55 °C`)

- **Generated (UTC):** `2026-12-31T20:12:28Z` | **Tool:** `equilibrator-api 0.6.0` (isolated `eq_env`)
- **Conditions:** `pH = 7.0`, `I = 0.15 M`, `pMg = 3.0`, `[Prop]=[But]=[EtOH] = 1 mM`, `[Ac] = 5 mM`, `[For] = 10 µM`, `[CO₂(aq)] = 10 mM`, `[CH₄(aq)] = 0.8 mM`, `pH₂_nom = 5 Pa` (`35 °C`) / `10 Pa` (`55 °C`).
- **`328 K (55 °C)` temperature caveat:** `equilibrator-api 0.6.0` lacks full `ΔH°` enthalpy terms (`standard_dg_prime()` shifts `35 → 55 °C` only via Legendre `pH`/`I` transform where `Δn_H+ ≠ 0`); `RT ln(Q)` and Henry's law `k_H(T)` include exact `T` scaling. State `±5–10 kJ/mol` uncertainty for `55 °C` reactions.

| Pool | Rxn ID | Mode | Module | `ΔG°′` (kJ/mol) | `ΔG′_nom` (kJ/mol) | Feasible? | `pH₂` Rule |
|---|---|---|---|---:|---:|---|---|
| `Pool_A_35C` | `MIET_M1_Prop_H2` | `MIET_H2` | `M1` | `+135.48` | **`-3.85`** | **`YES`** | `pH2 < 8.25 Pa` |
| `Pool_A_35C` | `MIET_M2_But_H2` | `MIET_H2` | `M2` | `+84.54` | **`-12.67`** | **`YES`** | `pH2 < 59.32 Pa` |
| `Pool_A_35C` | `MIET_M3_EtOH_H2` | `MIET_H2` | `M3` | `+41.34` | **`-42.30`** | **`YES`** | `pH2 < 19239.37 Pa` |
| `Pool_A_35C` | `MIET_SAOB_Ac_H2` | `MIET_H2` | `SAOB` | `+185.87` | **`+0.32`** | **`NO`** | `pH2 < 4.85 Pa` |
| `Pool_A_35C` | `MIET_M4_H2_CH4` | `MIET_H2` | `M4` | `-195.10` | **`-26.04`** | **`YES`** | `pH2 > 0.39 Pa` |
| `Pool_A_35C` | `MIET_M1_Prop_For` | `MIET_FOR` | `M1` | `+67.83` | **`+7.06`** | **`NO`** | `H2-indep` |
| `Pool_A_35C` | `MIET_M2_But_For` | `MIET_FOR` | `M2` | `+39.44` | **`-5.41`** | **`YES`** | `H2-indep` |
| `Pool_A_35C` | `MIET_M3_EtOH_For` | `MIET_FOR` | `M3` | `-3.76` | **`-35.03`** | **`YES`** | `H2-indep` |
| `Pool_A_35C` | `MIET_M4f_For_CH4` | `MIET_FOR` | `M4f` | `-104.90` | **`-40.57`** | **`YES`** | `H2-indep` |
| `Pool_A_35C` | `M5_Ac_to_CH4` | `BOTH` | `M5` | `-9.22` | **`-25.72`** | **`YES`** | `H2-indep` |
| `Pool_A_35C` | `DIET_NET_Prop_CH4` | `DIET` | `M1+M4` | `-43.39` | **`-93.50`** | **`YES`** | `H2-indep` |
| `Pool_A_35C` | `DIET_NET_But_CH4` | `DIET` | `M2+M4` | `-26.02` | **`-51.39`** | **`YES`** | `H2-indep` |
| `Pool_A_35C` | `DIET_NET_EtOH_CH4` | `DIET` | `M3+M4` | `-112.42` | **`-110.64`** | **`YES`** | `H2-indep` |
| `Pool_A_35C` | `DIET_NET_Ac_CH4` | `DIET` | `SAOB+M4` | `-9.22` | **`-25.72`** | **`YES`** | `H2-indep` |
| `Pool_B_55C` | `MIET_M1_Prop_H2` | `MIET_H2` | `M1` | `+135.48` | **`-8.02`** | **`YES`** | `pH2 < 26.65 Pa` |
| `Pool_B_55C` | `MIET_M2_But_H2` | `MIET_H2` | `M2` | `+81.71` | **`-18.58`** | **`YES`** | `pH2 < 300.91 Pa` |
| `Pool_B_55C` | `MIET_M3_EtOH_H2` | `MIET_H2` | `M3` | `+38.51` | **`-47.32`** | **`YES`** | `pH2 < 58360.41 Pa` |
| `Pool_B_55C` | `MIET_SAOB_Ac_H2` | `MIET_H2` | `SAOB` | `+188.70` | **`-2.40`** | **`YES`** | `pH2 < 12.46 Pa` |
| `Pool_B_55C` | `MIET_M4_H2_CH4` | `MIET_H2` | `M4` | `-195.10` | **`-21.55`** | **`YES`** | `pH2 > 1.39 Pa` |
| `Pool_B_55C` | `MIET_M1_Prop_For` | `MIET_FOR` | `M1` | `+59.32` | **`-5.39`** | **`YES`** | `H2-indep` |
| `Pool_B_55C` | `MIET_M2_But_For` | `MIET_FOR` | `M2` | `+30.94` | **`-16.82`** | **`YES`** | `H2-indep` |
| `Pool_B_55C` | `MIET_M3_EtOH_For` | `MIET_FOR` | `M3` | `-12.26` | **`-45.56`** | **`YES`** | `H2-indep` |
| `Pool_B_55C` | `MIET_M4f_For_CH4` | `MIET_FOR` | `M4f` | `-93.56` | **`-25.07`** | **`YES`** | `H2-indep` |
| `Pool_B_55C` | `M5_Ac_to_CH4` | `BOTH` | `M5` | `-6.39` | **`-23.96`** | **`YES`** | `H2-indep` |
| `Pool_B_55C` | `DIET_NET_Prop_CH4` | `DIET` | `M1+M4` | `-43.39` | **`-96.76`** | **`YES`** | `H2-indep` |
| `Pool_B_55C` | `DIET_NET_But_CH4` | `DIET` | `M2+M4` | `-31.68` | **`-58.71`** | **`YES`** | `H2-indep` |
| `Pool_B_55C` | `DIET_NET_EtOH_CH4` | `DIET` | `M3+M4` | `-118.08` | **`-116.19`** | **`YES`** | `H2-indep` |
| `Pool_B_55C` | `DIET_NET_Ac_CH4` | `DIET` | `SAOB+M4` | `-6.39` | **`-23.96`** | **`YES`** | `H2-indep` |
