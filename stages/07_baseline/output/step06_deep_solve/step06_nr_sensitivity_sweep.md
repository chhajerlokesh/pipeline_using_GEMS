# Stage 7 — Step 7.6C: `NR` / Proxy Uptake Bound Sensitivity Sweep (`14 × 3 = 42` Runs)

- **Generated (UTC):** `2026-12-31T19:39:15Z`
- Includes **`gsu` biofilm (`-1.10`) vs planktonic (`-3.0, -6.0`)** and all `NR`/proxy uptake bounds from Sheet 2.
- **Important finding (flat `gsu` / `pth` sweeps):** In solo `step01_medium/` (without bulk `Fe³⁺`/`fumarate`/syntrophic sink), **`gsu` (`0.01831 h⁻¹`) and `pth` (`0.01390 h⁻¹`) show `0.0000` primary-substrate uptake** and hit the basal reducing-agent/trace-AA caps (`EX_cpd00084_e0` `L-Cysteine = -1.000`, `L-Serine = -0.100`, `pth` `L-Met = -0.100`). Tighten `L-Cysteine` (`≤ -0.05` or `0`) during Stage `8–9` coculture stoichiometry tests so it cannot substitute for `acetate`/`propionate`!

| Code | Substrate | `lb` | `μ` (h⁻¹) | `v_CH₄` | `v_H₂` | `v_DIET_e` | Note |
|---|---|---:|---:|---:|---:|---:|---|
| `gsu` | `acetate` | `-1.10` | **`0.01831`** | `+0.000` | `+0.676` | `+0.000` | Biofilm vmax (-1.10) vs planktonic (-3, -6) |
| `gsu` | `acetate` | `-3.00` | **`0.01831`** | `+0.000` | `+0.676` | `+0.000` | Biofilm vmax (-1.10) vs planktonic (-3, -6) |
| `gsu` | `acetate` | `-6.00` | **`0.01831`** | `+0.000` | `+0.676` | `+0.000` | Biofilm vmax (-1.10) vs planktonic (-3, -6) |
| `gme` | `ethanol` | `-1.00` | **`0.00850`** | `+0.000` | `+0.000` | `+10.332` | DIET donor EtOH NR sweep |
| `gme` | `ethanol` | `-5.00` | **`0.06385`** | `+0.000` | `+0.000` | `+48.118` | DIET donor EtOH NR sweep |
| `gme` | `ethanol` | `-10.00` | **`0.13304`** | `+0.000` | `+0.000` | `+95.351` | DIET donor EtOH NR sweep |
| `gme` | `propionate` | `-0.50` | **`0.00000`** | `+0.000` | `+0.000` | `+0.000` | DIET donor Prop NR sweep |
| `gme` | `propionate` | `-2.00` | **`0.01068`** | `+0.000` | `+0.000` | `+25.930` | DIET donor Prop NR sweep |
| `gme` | `propionate` | `-5.00` | **`0.03485`** | `+0.000` | `+0.000` | `+63.470` | DIET donor Prop NR sweep |
| `gme` | `butyrate` | `-0.50` | **`0.00784`** | `+0.000` | `+0.000` | `+8.453` | DIET donor But NR sweep |
| `gme` | `butyrate` | `-2.00` | **`0.04738`** | `+0.000` | `+0.000` | `+31.158` | DIET donor But NR sweep |
| `gme` | `butyrate` | `-5.00` | **`0.12644`** | `+0.000` | `+0.000` | `+76.569` | DIET donor But NR sweep |
| `sat` | `butyrate` | `-0.50` | **`0.02293`** | `+0.000` | `+1.906` | `+0.000` | Syntroph But NR sweep |
| `sat` | `butyrate` | `-1.00` | **`0.02523`** | `+0.000` | `+2.675` | `+0.000` | Syntroph But NR sweep |
| `sat` | `butyrate` | `-2.00` | **`0.02523`** | `+0.000` | `+2.675` | `+0.000` | Syntroph But NR sweep |
| `pth` | `propionate` | `-0.25` | **`0.01390`** | `+0.000` | `+0.000` | `+0.000` | Pool B Prop NR sweep |
| `pth` | `propionate` | `-0.50` | **`0.01390`** | `+0.000` | `+0.000` | `+0.000` | Pool B Prop NR sweep |
| `pth` | `propionate` | `-1.00` | **`0.01390`** | `+0.000` | `+0.000` | `+0.000` | Pool B Prop NR sweep |
| `dpr` | `propionate` | `-0.50` | **`0.02349`** | `+0.000` | `+2.521` | `+0.000` | SRB Prop NR sweep (w/ SO4=-10) |
| `dpr` | `propionate` | `-1.00` | **`0.02623`** | `+0.000` | `+3.893` | `+0.000` | SRB Prop NR sweep (w/ SO4=-10) |
| `dpr` | `propionate` | `-2.00` | **`0.03003`** | `+0.000` | `+6.819` | `+0.000` | SRB Prop NR sweep (w/ SO4=-10) |
| `mma` | `acetate` | `-4.00` | **`0.03735`** | `+4.659` | `+0.000` | `+0.000` | Mixotroph Ac proxy sweep |
| `mma` | `acetate` | `-8.00` | **`0.05818`** | `+8.259` | `+0.000` | `+0.000` | Mixotroph Ac proxy sweep |
| `mma` | `acetate` | `-16.00` | **`0.09898`** | `+15.476` | `+0.000` | `+0.000` | Mixotroph Ac proxy sweep |
| `mvc` | `acetate` | `-4.00` | **`0.05002`** | `+4.539` | `+0.000` | `+0.000` | Not-in-WB Ac proxy sweep |
| `mvc` | `acetate` | `-8.00` | **`0.07323`** | `+8.151` | `+0.000` | `+0.000` | Not-in-WB Ac proxy sweep |
| `mvc` | `acetate` | `-16.00` | **`0.11770`** | `+15.388` | `+0.000` | `+0.000` | Not-in-WB Ac proxy sweep |
| `mfi` | `h2` | `-10.00` | **`0.03658`** | `+2.603` | `-10.000` | `+0.000` | M4 H2 NR sweep |
| `mfi` | `h2` | `-40.00` | **`0.08246`** | `+9.778` | `-40.000` | `+0.000` | M4 H2 NR sweep |
| `mfi` | `h2` | `-80.00` | **`0.13932`** | `+18.969` | `-80.000` | `+0.000` | M4 H2 NR sweep |
| `mhu` | `h2` | `-10.00` | **`0.03996`** | `+2.628` | `-10.000` | `+0.000` | M4 H2 NR sweep |
| `mhu` | `h2` | `-40.00` | **`0.07040`** | `+9.940` | `-40.000` | `+0.000` | M4 H2 NR sweep |
| `mhu` | `h2` | `-80.00` | **`0.07040`** | `+19.940` | `-80.000` | `+0.000` | M4 H2 NR sweep |
| `mbg` | `h2` | `-10.00` | **`0.01787`** | `+2.497` | `-10.000` | `+0.000` | M4 H2 NR sweep |
| `mbg` | `h2` | `-40.00` | **`0.02205`** | `+9.967` | `-40.000` | `+0.000` | M4 H2 NR sweep |
| `mbg` | `h2` | `-80.00` | **`0.02205`** | `+19.967` | `-80.000` | `+0.000` | M4 H2 NR sweep |
| `metz` | `h2` | `-10.00` | **`0.01602`** | `+2.321` | `-10.000` | `+0.000` | Pool B M4 H2 NR sweep |
| `metz` | `h2` | `-40.00` | **`0.05855`** | `+9.015` | `-40.000` | `+0.000` | Pool B M4 H2 NR sweep |
| `metz` | `h2` | `-80.00` | **`0.11330`** | `+17.978` | `-80.000` | `+0.000` | Pool B M4 H2 NR sweep |
| `mth` | `h2` | `-10.00` | **`0.03021`** | `+2.697` | `-10.000` | `+0.000` | Pool B M4 H2 NR sweep |
| `mth` | `h2` | `-40.00` | **`0.08684`** | `+9.630` | `-40.000` | `+0.000` | Pool B M4 H2 NR sweep |
| `mth` | `h2` | `-80.00` | **`0.14991`** | `+18.449` | `-80.000` | `+0.000` | Pool B M4 H2 NR sweep |
