# Stage 7 — Step 7.3b: `eQuilibrator 3.0` Transformed `ΔG′` & Syntrophic `pH₂` Windows (`35 °C` & `55 °C`)

- **Generated (UTC):** `2026-12-31T19:51:15Z` | **Tool:** `equilibrator-api 0.6.0` (isolated `eq_env`)
- **Conditions:** `pH = 7.0`, `I = 0.15 M`, `pMg = 3.0`, `[Prop]=[But]=[EtOH] = 1 mM`, `[Ac] = 5 mM`, `[For] = 0.1 mM`, `[CO₂(aq)] = 10 mM`, `[CH₄(aq)] = 0.8 mM`; `H₂(aq)` via Henry's law + van 't Hoff `T` correction.
- **Significance:** Gives the exact thermodynamic `pH₂` ceiling where donor oxidation (`ΔG′ < 0`) AND hydrogenotrophic methanogenesis (`ΔG′ < 0`) proceed simultaneously!
- **Simultaneous syntrophic `pH₂` windows (`ΔG′ < 0` for both donor & `M4`):**
  - `35 °C` (`Pool_A_35C`): **`M1` propionate `0.39–8.25 Pa`** · **`M2` butyrate `0.39–59.32 Pa`** · **`SAOB` acetate `0.39–4.85 Pa`** · **`M3` ethanol `0.39–19,239 Pa`**.
  - `55 °C` (`Pool_B_55C`): **`M1` propionate `1.39–26.65 Pa`** · **`M2` butyrate `1.39–300.91 Pa`** · **`SAOB` acetate `1.39–12.46 Pa`** · **`M3` ethanol `1.39–58,360 Pa`**.
- **Temperature-correction caveat (`equilibrator-api 0.6.0`):** Component-contribution `ΔG°` lacks full `ΔH°` enthalpy terms, so `standard_dg_prime()` shifts across `35 → 55 °C` only via the Legendre proton/ionic-strength transform (`±2.83 kJ/mol` where `Δn_H+ ≠ 0`); `RT ln(Q)` and Henry's law `k_H(T)` include exact `T` scaling. Also, `M1_Prop_to_For` is `+24.75 kJ/mol` at `[For] = 0.1 mM` (requires low-µM formate to be exergonic).

| Temp | Reaction | `ΔG°′` (kJ/mol) | Feasibility Rule | `0.1 Pa` | `1 Pa` | `10 Pa` | `100 Pa` | `1 kPa` | `10 kPa` |
|---|---|---:|---|---:|---:|---:|---:|---:|---:|
| `Pool_A_35C` | `M1_Prop_to_H2` | `+135.48` | **`pH2 < 8.25 Pa`** | `-33.91` | `-16.22` | `+1.48` | `+19.18` | `+36.88` | `+54.58` |
| `Pool_A_35C` | `M2_But_to_H2` | `+84.54` | **`pH2 < 59.32 Pa`** | `-32.72` | `-20.92` | `-9.12` | `+2.68` | `+14.47` | `+26.27` |
| `Pool_A_35C` | `M3_EtOH_to_H2` | `+41.34` | **`pH2 < 19239.37 Pa`** | `-62.35` | `-50.55` | `-38.75` | `-26.95` | `-15.15` | `-3.35` |
| `Pool_A_35C` | `SAOB_Ac_to_H2` | `+185.87` | **`pH2 < 4.85 Pa`** | `-39.77` | `-16.17` | `+7.43` | `+31.02` | `+54.62` | `+78.22` |
| `Pool_A_35C` | `M4_H2_CO2_CH4` | `-195.10` | **`pH2 > 0.39 Pa`** | `+14.05` | `-9.55` | `-33.14` | `-56.74` | `-80.34` | `-103.94` |
| `Pool_A_35C` | `M4f_For_to_CH4` | `-104.90` | **`YES (H2-indep)`** | `-64.17` | `-64.17` | `-64.17` | `-64.17` | `-64.17` | `-64.17` |
| `Pool_A_35C` | `M5_Ac_to_CH4` | `-9.22` | **`YES (H2-indep)`** | `-25.72` | `-25.72` | `-25.72` | `-25.72` | `-25.72` | `-25.72` |
| `Pool_A_35C` | `H2_CO2_to_For` | `-22.55` | **`pH2 > 206.48 Pa`** | `+19.56` | `+13.66` | `+7.76` | `+1.86` | `-4.04` | `-9.94` |
| `Pool_A_35C` | `M1_Prop_to_For` | `+67.83` | **`NO`** | `+24.75` | `+24.75` | `+24.75` | `+24.75` | `+24.75` | `+24.75` |
| `Pool_B_55C` | `M1_Prop_to_H2` | `+135.48` | **`pH2 < 26.65 Pa`** | `-45.72` | `-26.87` | `-8.02` | `+10.82` | `+29.67` | `+48.52` |
| `Pool_B_55C` | `M2_But_to_H2` | `+81.71` | **`pH2 < 300.91 Pa`** | `-43.71` | `-31.14` | `-18.58` | `-6.01` | `+6.55` | `+19.12` |
| `Pool_B_55C` | `M3_EtOH_to_H2` | `+38.51` | **`pH2 < 58360.41 Pa`** | `-72.45` | `-59.88` | `-47.32` | `-34.76` | `-22.19` | `-9.63` |
| `Pool_B_55C` | `SAOB_Ac_to_H2` | `+188.70` | **`pH2 < 12.46 Pa`** | `-52.66` | `-27.53` | `-2.40` | `+22.73` | `+47.86` | `+72.99` |
| `Pool_B_55C` | `M4_H2_CO2_CH4` | `-195.10` | **`pH2 > 1.39 Pa`** | `+28.71` | `+3.58` | `-21.55` | `-46.68` | `-71.81` | `-96.94` |
| `Pool_B_55C` | `M4f_For_to_CH4` | `-93.56` | **`YES (H2-indep)`** | `-50.20` | `-50.20` | `-50.20` | `-50.20` | `-50.20` | `-50.20` |
| `Pool_B_55C` | `M5_Ac_to_CH4` | `-6.39` | **`YES (H2-indep)`** | `-23.96` | `-23.96` | `-23.96` | `-23.96` | `-23.96` | `-23.96` |
| `Pool_B_55C` | `H2_CO2_to_For` | `-25.38` | **`pH2 > 137.97 Pa`** | `+19.73` | `+13.44` | `+7.16` | `+0.88` | `-5.40` | `-11.69` |
| `Pool_B_55C` | `M1_Prop_to_For` | `+59.32` | **`NO`** | `+13.46` | `+13.46` | `+13.46` | `+13.46` | `+13.46` | `+13.46` |
