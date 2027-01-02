# Stage 8 — Step 8.6B: `328.15 K (55 °C)` `ΔH°` van 't Hoff Check (`eQuilibrator 0.6.0` vs Literature)

- **Generated (UTC):** `2027-01-01T05:13:51Z` — quantifies the exact missing-`ΔH°` bias in `equilibrator-api 0.6.0` via Gibbs–Helmholtz `ΔG°(328.15 K) = ΔG°(298.15)·(T₂/T₁) + ΔH°_r·(1 − T₂/T₁)`.
- **Sources:** Thauer et al. (1977) *Bacteriol. Rev.* 41:100–180; Amend & Shock (2001) *FEMS Microbiol. Rev.* 25:175–243; Hattori (2008) *Microbes Environ.* 23:118–127.

| Reaction | `ΔH°` (kJ/mol) | `ΔG°′` `25 °C` | `55 °C` `eq 0.6` | `55 °C` van 't Hoff | Bias (`vh − eq`) | `pH₂` crit (`eq`) | `pH₂` crit (`vh`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `MIET_M1_Prop_H2` | `+136.0` | `+135.48` | `+135.48` | **`+135.42`** | `-0.05` | `26.65 Pa` | **`26.82 Pa`** |
| `MIET_M2_But_H2` | `+102.0` | `+85.95` | `+81.71` | **`+84.34`** | `+2.63` | `300.91 Pa` | **`185.74 Pa`** |
| `MIET_M3_EtOH_H2` | `+74.0` | `+42.75` | `+38.51` | **`+39.60`** | `+1.10` | `58360.41 Pa` | **`47713.22 Pa`** |
| `MIET_SAOB_Ac_H2` | `+158.0` | `+184.46` | `+188.70` | **`+187.12`** | `-1.58` | `12.46 Pa` | **`14.41 Pa`** |
| `MIET_M4_H2_CH4` | `-229.0` | `-195.10` | `-195.10` | **`-191.68`** | `+3.41` | `1.39 Pa` | **`1.90 Pa`** |
| `MIET_M4f_For_CH4` | `-135.0` | `-110.54` | `-93.56` | **`-108.08`** | `-14.52` | `H2-indep` | **`H2-indep`** |
| `M5_Ac_to_CH4` | `+12.0` | `-10.63` | `-6.39` | **`-12.91`** | `-6.52` | `H2-indep` | **`H2-indep`** |
