# Stage 4 — Step 4.2: Pools After O₂ & Temperature Filtering

- **Pool A set-point:** **`35 °C` (`308 K`)** — **`18`** strains pass primary temperature cut: `ckl, dpr, dsy, gme, gsu, mac, mba, mbg, mcj, mfi, mhu, mma, mmp, mvc, sat, sfu, son, swo`
- **Pool B set-point:** **`55 °C` (`328 K`)** — **`4`** strains pass: `metz, mth, mthr, pth`
- **Pool C (outside reactor):** **`4`** strains (negative controls): `cgt, pae, ppu, smar`
- **Excluded on temperature (`Tmax < 35 °C`):** **`1`** strain (`rfr` — `rfr` max `30 °C`, opt `25 °C`; kept only for optional `30 °C` sensitivity analysis).

| Code | Name | Tmin–Topt–Tmax (°C) | Pool | Status | Note |
|---|---|---|---|---|---|
| `cgt` | *Corynebacterium glutamicum* | `25.0–30.0–37.0` | **`Pool_C`** | `OUTSIDE_REACTOR_NEGATIVE_CONTROL` | O2 exclusion (Step 4.1); T=25-37 C (opt 30.0 C) |
| `ckl` | *Clostridium kluyveri* | `25.0–37.0–40.0` | **`Pool_A`** | `PASS` | Inside range 25-40 C (|Tset-Topt|=2.0 C) |
| `dpr` | *Desulfobulbus propionicus* | `10.0–39.0–43.0` | **`Pool_A`** | `PASS` | Inside range 10-43 C (|Tset-Topt|=4.0 C) |
| `dsy` | *Desulfitobacterium hafniense* | `20.0–37.0–45.0` | **`Pool_A`** | `PASS` | Inside range 20-45 C (|Tset-Topt|=2.0 C) |
| `gme` | *Geobacter metallireducens* | `15.0–30.0–40.0` | **`Pool_A`** | `PASS_SUBOPTIMAL_COOL_OR_WARM` | Inside range 15-40 C but |Tset-Topt|=5.0 C |
| `gsu` | *Geobacter sulfurreducens* | `25.0–30.0–35.0` | **`Pool_A`** | `PASS_UPPER_EDGE` | 35 C equals reported Tmax=35 C (|Tset-Topt|=5.0 C) |
| `mac` | *Methanosarcina acetivorans* | `20.0–37.5–45.0` | **`Pool_A`** | `PASS` | Inside range 20-45 C (|Tset-Topt|=2.5 C) |
| `mba` | *Methanosarcina barkeri* | `15.0–36.0–45.0` | **`Pool_A`** | `PASS` | Inside range 15-45 C (|Tset-Topt|=1.0 C) |
| `mbg` | *Methanoculleus bourgensis* | `25.0–41.0–50.0` | **`Pool_A`** | `PASS_SUBOPTIMAL_COOL_OR_WARM` | Inside range 25-50 C but |Tset-Topt|=6.0 C |
| `mcj` | *Methanothrix soehngenii* | `25.0–37.0–45.0` | **`Pool_A`** | `PASS` | Inside range 25-45 C (|Tset-Topt|=2.0 C) |
| `metz` | *Methanothermobacter sp. MT-2* | `40.0–60.0–75.0` | **`Pool_B`** | `PASS_SUBOPTIMAL_COOL` | Inside range 40-75 C but |Tset-Topt|=5.0 C |
| `mfi` | *Methanobacterium formicicum* | `28.0–37.5–45.0` | **`Pool_A`** | `PASS` | Inside range 28-45 C (|Tset-Topt|=2.5 C) |
| `mhu` | *Methanospirillum hungatei* | `20.0–37.0–45.0` | **`Pool_A`** | `PASS` | Inside range 20-45 C (|Tset-Topt|=2.0 C) |
| `mma` | *Methanosarcina mazei* | `10.0–35.0–45.0` | **`Pool_A`** | `PASS` | Inside range 10-45 C (|Tset-Topt|=0.0 C) |
| `mmp` | *Methanococcus maripaludis* | `20.0–38.0–45.0` | **`Pool_A`** | `PASS` | Inside range 20-45 C (|Tset-Topt|=3.0 C) |
| `mth` | *Methanothermobacter thermautotrophicus* | `40.0–65.0–75.0` | **`Pool_B`** | `PASS_SUBOPTIMAL_COOL` | Inside range 40-75 C but |Tset-Topt|=10.0 C |
| `mthr` | *Methanosarcina thermophila* | `30.0–52.5–55.0` | **`Pool_B`** | `PASS_SPANS_BOTH_ASSIGNED_NEAREST_OPT` | Range 30-55 C spans both 35 & 55 C; assigned Pool_B (|dT|=2.5 vs 17.5 C) |
| `mvc` | *Methanosarcina vacuolata* | `18.0–35.0–42.0` | **`Pool_A`** | `PASS` | Inside range 18-42 C (|Tset-Topt|=0.0 C) |
| `pae` | *Pseudomonas aeruginosa* | `4.0–37.0–42.0` | **`Pool_C`** | `OUTSIDE_REACTOR_NEGATIVE_CONTROL` | O2 exclusion (Step 4.1); T=4-42 C (opt 37.0 C) |
| `ppu` | *Pseudomonas putida* | `20.0–30.0–37.0` | **`Pool_C`** | `OUTSIDE_REACTOR_NEGATIVE_CONTROL` | O2 exclusion (Step 4.1); T=20-37 C (opt 30.0 C) |
| `pth` | *Pelotomaculum thermopropionicum* | `45.0–55.0–65.0` | **`Pool_B`** | `PASS` | Inside range 45-65 C (|Tset-Topt|=0.0 C) |
| `rfr` | *Rhodoferax ferrireducens* | `4.0–25.0–30.0` | **`EXCLUDED_TEMP_FAIL`** | `FAIL_TMAX_30_LT_35C` | Max growth temp 30 C < Pool A 35 C (opt 25.0 C); kept for optional 30 C sensitivity |
| `sat` | *Syntrophus aciditrophicus* | `25.0–35.0–40.0` | **`Pool_A`** | `PASS` | Inside range 25-40 C (|Tset-Topt|=0.0 C) |
| `sfu` | *Syntrophobacter fumaroxidans* | `20.0–37.0–40.0` | **`Pool_A`** | `PASS` | Inside range 20-40 C (|Tset-Topt|=2.0 C) |
| `smar` | *Serratia marcescens* | `10.0–30.0–37.0` | **`Pool_C`** | `OUTSIDE_REACTOR_NEGATIVE_CONTROL` | O2 exclusion (Step 4.1); T=10-37 C (opt 30.0 C) |
| `son` | *Shewanella oneidensis* | `4.0–29.0–35.0` | **`Pool_A`** | `PASS_UPPER_EDGE` | 35 C equals reported Tmax=35 C (|Tset-Topt|=6.0 C) |
| `swo` | *Syntrophomonas wolfei* | `25.0–36.0–40.0` | **`Pool_A`** | `PASS` | Inside range 25-40 C (|Tset-Topt|=1.0 C) |
