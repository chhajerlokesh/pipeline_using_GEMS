# Stage 12 — Step 12.2: Designed Interactions, Competition Pairs & DIET Overtake Thresholds (v2 Remediated)

> **Designation:** Preliminary in-silico consortium design, pending experimental calibration.
> **Generated (UTC):** `2027-01-01T11:39:24Z` | **Mode:** Documentation only (no simulation)

## 1. Complete Within-Consortium Pair Coverage (100% of `C(K,2)` Pairs!)
- Total `(consortium × pair)` edges documented: **`61/61`** — **`H2_COMPETITOR`**: `1`, **`METH_METH`**: `13`, **`OX_METH`**: `37`, **`OX_OX`**: `10`.
- **`METH_METH` shared-acetate competition now explicitly documented** (e.g., `mcj` `Ac Ks = 1.2 mM` vs `mma = 3.0 mM` / `mvc = NR` in `01536` & `01532`; `mac = NR` vs `mma = 3.0 mM` in `02154`) plus **`OX_OX` pairs** (`dpr+sfu`, `dpr+gme`, `gme+sfu`). These intra-guild pairs were not run in Stage 8.6 (`OX_METH` focus) and are labeled `Literature-informed hypothesis`.
- **Signature `DIET` donor→acceptor edges (Stage 8.6):** `gme+mcj` (`μ*=0.09364, e⁻=±26.319, CH₄=+1.108`), `gme+mma` (`0.06810, ±30.954, +3.527`), `gme+mba` (`0.06871`, `15.7×` over `MIET`), `gme+mac` (`0.05199, ±22.781, +4.558`).
- **`H₂` competitor pair inside portfolio:** `metz+mth` in `Pool_B_K4_00007` (`MRO = 0.1818`).

## 2. DIET Capacity at Which DIET Overtakes MIET (`step12_02_diet_overtake_thresholds.tsv`)
- **For growth rate (`μ*`):** across **`16/21`** raw swept Pool A DIET consortia (`02154`, `01536`, `00615`), **`DIET` overtakes `MIET` at `≤ 40 mmol e⁻/gDW/h`**; **`2/21`** (`01505`, `gme+mba`) at **`≤ 5`**; **`2/21`** (`01956`, `00559`) at **`≤ 80`**; **`1/21`** (`02155`) was listed `<= 0` due to `presolve=False` cycling (corrected in Stage 9.10: `MIET μ*=0.07390` vs `DIET 0.11160`).
- **For `CH₄` flux at `μ*`:** **`18/21` show `NEVER_IN_0_80`** (biomass carbon diversion).
- **Note on `01532`, `01147`, `00007`, `00005`, `00038`, `00002`:** absent from `step04_diet_vs_miet_crossover.tsv` because they are `MIET`-only consortia (non-wired `mfi`/`mhu`/`mth`/`metz`).

## 3. SteadyCom vs. Unforced Dynamic `dFBA` Mode Contrast (Stage 11b)
- Pure **`DIET` `R01_DIET_02154_batch`**: **`4.57113 mmol CH₄`** (`Ac 5 → 0`, `Prop → 9.8924`, `But 5.0000`, `EtOH 10.0001`); `VFA_NO_AC`: **`0.37350 mmol CH₄`**.
- **`MIET` `R05_MIET_01532_batch`**: **`28.68700 mmol CH₄`** (all 4 substrates consumed; `4/5` CSTR persistence vs `2/5` pure `DIET` at `D=0.02 h⁻¹`; lowering `D` to `0.00417 h⁻¹` restores **`5/5`** in `02154`).

## 4. Thermodynamic Context (`ΔG′` 35 °C / 55 °C) & Auxotrophy Summary
| Pool | Half-reaction | `n_e` | `E′` (V vs SHE) | `ΔG′` @ `−0.30 V` |
|---|---|---:|---|---|
| `Pool_A_35C` | `DIET_DON_Prop` (donor) | 6 | `-0.3030 V` | `-1.73 kJ/mol` |
| `Pool_A_35C` | `DIET_DON_But` (donor) | 4 | `-0.3292 V` | `-11.26 kJ/mol` |
| `Pool_A_35C` | `DIET_DON_EtOH` (donor) | 4 | `-0.4059 V` | `-40.89 kJ/mol` |
| `Pool_A_35C` | `DIET_DON_Ac` (donor) | 8 | `-0.2959 V` | `+3.15 kJ/mol` |
| `Pool_A_35C` | `DIET_ACC_CO2` (acceptor) | 8 | `-0.2626 V` | `-28.86 kJ/mol` |
| `Pool_B_55C` | `DIET_DON_Prop` (donor) | 6 | `-0.3392 V` | `-22.71 kJ/mol` |
| `Pool_B_55C` | `DIET_DON_But` (donor) | 4 | `-0.3735 V` | `-28.37 kJ/mol` |
| `Pool_B_55C` | `DIET_DON_EtOH` (donor) | 4 | `-0.4480 V` | `-57.11 kJ/mol` |
| `Pool_B_55C` | `DIET_DON_Ac` (donor) | 8 | `-0.3285 V` | `-21.99 kJ/mol` |
| `Pool_B_55C` | `DIET_ACC_CO2` (acceptor) | 8 | `-0.2975 V` | `-1.97 kJ/mol` |

- **`55 °C` van 't Hoff `ΔH°` bias (`vh − eq0.6`):** `MIET_M1_Prop_H2=-0.05`; `MIET_M2_But_H2=+2.63`; `MIET_M3_EtOH_H2=+1.10`; `MIET_SAOB_Ac_H2=-1.58`; `MIET_M4_H2_CH4=+3.41`; `MIET_M4f_For_CH4=-14.52`; `M5_Ac_to_CH4=-6.52` kJ/mol.
- **Auxotrophy KO cross-check (Stage 7.6B):** **`9` `LIKELY_TRUE_GENOMIC_AUX`** vs **`21` `LIKELY_MODEL_ANNOTATION_GAP`** (+ `mbg` synthetic-lethal `Gly+Ser`).
