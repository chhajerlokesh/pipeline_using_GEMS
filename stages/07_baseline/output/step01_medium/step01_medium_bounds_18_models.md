# Stage 7 — Step 7.1: Defined Basal Anaerobic Medium & Organism Bounds (`18 / 18` GEMs)

- **Generated (UTC):** `2026-12-31T19:20:59Z` | **Solver:** `HiGHS` (`scipy 1.15.2` inside `cobra 0.32.1`)
- **Raw data:** `stages/07_baseline/raw-data/stage07_medium_bounds_auxotrophy_50doi.xlsx` (`50` verified DOIs, SHA-256 `cd9be0bb...`)
- **Strict anoxia:** `EX_o2 = (0, 0)` on `18/18`; `EX_so4 = 0` except `dpr` SRB test (`-10`) and tiny `-0.1` trace assimilation where required.

| Code | Role | Primary Substrate(s) | EA | DIET | GAM / NGAM | `μ` (h⁻¹) | Provenance |
|---|---|---|---|---|---|---:|---|
| `dpr` | `DONOR` | `propionate=EX_cpd00141_e0:-1.0` | `so4` | `OFF` | `40.17 / 0.00` | **`0.02623`** | WB_NR(Prop=-1.00 + SO4=-10 SRB test; also DIET) |
| `gme` | `DONOR` | `acetate=EX_ac_e:-7.86` | `NONE` | `EXPORT` | `79.30 / 0.81` | **`0.04127`** | WB_EXACT(Ac=-7.86;GAM=79.2,NGAM=0.81) |
| `gsu` | `DONOR` | `acetate=EX_cpd00029_e0:-1.1` | `NONE` | `EXPORT` | `40.17 / 0.00` | **`0.01831`** | WB_EXACT(Ac=-1.10 biofilm vmax;planktonic higher) |
| `mac` | `METHANOGEN` | `acetate=EX_ac_e:-8.0` | `NONE` | `OFF` | `65.00 / 2.50` | **`0.04576`** | WB_REF(Ac=-8.00 iAF692 ref;iMB745 NGAM=2.5) |
| `mba` | `METHANOGEN` | `acetate=EX_ac_e:-8.0` | `NONE` | `OFF` | `65.18 / 2.00` | **`0.04810`** | WB_EXACT(Ac=-8.00;iMG746 GAM=65.2,NGAM=2.0) |
| `mbg` | `METHANOGEN` | `h2=EX_cpd11640_e0:-40.0;acetate=EX_cpd00029_e0:-0.2` | `NONE` | `OFF` | `30.20 / 0.00` | **`0.02205`** | WB_NR(H2=-40.00;Ac_assim=-0.20) |
| `mcj` | `METHANOGEN` | `acetate=EX_cpd00029_e0:-1.79` | `NONE` | `OFF` | `30.20 / 0.00` | **`0.02659`** | WB_EXACT_REF(Ac=-1.79 granule;FOR=0) |
| `metz` | `METHANOGEN` | `h2=EX_cpd11640_e0:-40.0;acetate=EX_cpd00029_e0:-0.2` | `NONE` | `OFF` | `30.20 / 0.00` | **`0.05855`** | NOT_IN_WB(H2=-40.00;Ac_assim=-0.20;Pool B) |
| `mfi` | `METHANOGEN` | `h2=EX_cpd11640_e0:-40.0;acetate=EX_cpd00029_e0:-0.2` | `NONE` | `OFF` | `30.20 / 0.00` | **`0.08246`** | WB_NR_H2(H2=-40.00;FOR_max=-37.00 exact) |
| `mhu` | `METHANOGEN` | `h2=EX_cpd11640_e0:-40.0;acetate=EX_cpd00029_e0:-0.2` | `NONE` | `OFF` | `30.20 / 0.00` | **`0.07040`** | WB_NR_H2(H2=-40.00;FOR_max=-44.00 exact) |
| `mma` | `METHANOGEN` | `acetate=EX_cpd00029_e0:-8.0` | `NONE` | `OFF` | `30.20 / 0.00` | **`0.05818`** | WB_PROXY(Ac=-8.00;FOR=0) |
| `mth` | `METHANOGEN` | `h2=EX_h2_e:-40.0` | `NONE` | `OFF` | `NA / 0.00` | **`0.08684`** | NOT_IN_WB(H2=-40.00;FOR=0 no fdhC;Pool B) |
| `mthr` | `METHANOGEN` | `acetate=EX_cpd00029_e0:-14.0` | `NONE` | `OFF` | `30.20 / 0.00` | **`0.10649`** | WB_EXACT(Ac=-14.00;H2=0;FOR=0;Pool B) |
| `mvc` | `METHANOGEN` | `acetate=EX_cpd00029_e0:-8.0` | `NONE` | `OFF` | `30.20 / 0.00` | **`0.07323`** | NOT_IN_WB(Ac=-8.00 Methanosarcina proxy;FOR=0) |
| `pth` | `DONOR` | `propionate=EX_cpd00141_e0:-0.5` | `NONE` | `OFF` | `41.31 / 0.00` | **`0.01390`** | WB_NR(Prop=-0.50 default; Pool B 55C) |
| `sat` | `DONOR` | `butyrate=EX_cpd00211_e0:-1.0` | `NONE` | `EXPORT` | `40.17 / 0.00` | **`0.02523`** | WB_NR(But=-1.00 default ceiling) |
| `sfu` | `DONOR` | `propionate=EX_cpd00141_e0:-0.375` | `NONE` | `EXPORT` | `40.17 / 0.00` | **`0.02369`** | WB_EXACT(Prop=-0.375=9mmol/gDW/d) |
| `swo` | `DONOR` | `butyrate=EX_cpd00211_e0:-0.708` | `NONE` | `OFF` | `41.31 / 0.00` | **`0.02135`** | WB_EXACT(But=-0.708=17mmol/gDW/d) |
