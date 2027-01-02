# Stage 4 Cross-Verification Report: 109-DOI Workbook vs. Stage 4 v1 & Stage 3.2 VFDB

- **Generated (UTC):** `2026-12-31T07:36:18Z`
- **Workbook:** `stages/04_filter/raw-data/step45_verified_kinetics_109doi.xlsx` (`27,899 B`)
- **Sheet 1:** `27/27` exact strain codes match Stage 4 v1 (`0` missing, `0` extra)
- **Sheet 1 summary formulas verified:** `27` organisms, **`11` Pool A `KEEP*`**, **`2` `BSL-2` Veto** (`pae`, `smar`)
- **Sheet 1 numeric cell counts:** `H2 Ks/Km (uM)`=`4`, `H2 Threshold (Pa)`=`8`, `Acetate Ks/Km (mM)`=`7`, `Acetate Threshold (mM)`=`4`, `Propionate Ks/Km (mM)`=`0`, `Butyrate Ks/Km (mM)`=`0`, `Ethanol Ks/Km (mM)`=`0`, `Formate Ks/Km (mM)`=`3`, `mu_max (h-1)`=`22`
- **Sheet 2 key ratios (computed):** `mba/mcj` Acetate `Ks` ratio = **`3.83x`** (`4.60/1.20` mM); Threshold ratio = **`168.57x`** (`1.180/0.007` mM)
- **Sheet 3:** `8` bioaugmentation & DIET parameter rows exported
- **Sheet 4:** `109` unique verified DOIs; **missing cross-sheet DOI citations = `0`**

## 1. Decision Distribution (`Step 4.5 Decision`)

| Decision | Count | Strains |
|---|---:|---|
| `CAUTION (SRB Competition Risk)` | `1` | `dpr` |
| `EXCLUDE (Marine Salinity)` | `1` | `mmp` |
| `EXCLUDE (No AD DIET Evidence)` | `1` | `rfr` |
| `EXCLUDE (Off-Target Dechlorinator)` | `1` | `dsy` |
| `HARD VETO (BSL-2 Pathogen)` | `2` | `pae, smar` |
| `HOLD (Missing Kinetics)` | `1` | `mvc` |
| `HOLD (Secondary Syntroph)` | `1` | `sat` |
| `KEEP (MIET Benchmark / Competitor)` | `1` | `mfi` |
| `KEEP (Pool A Butyrate Syntroph)` | `1` | `swo` |
| `KEEP (Pool A Candidate)` | `1` | `mma` |
| `KEEP (Pool A Core)` | `1` | `mba` |
| `KEEP (Pool A DIET / Ac Donor)` | `1` | `gsu` |
| `KEEP (Pool A DIET Donor Core)` | `1` | `gme` |
| `KEEP (Pool A High-Affinity Ac)` | `1` | `mcj` |
| `KEEP (Pool A MIET / H2 Sink)` | `1` | `mbg` |
| `KEEP (Pool A MIET Partner)` | `1` | `mhu` |
| `KEEP (Pool A Salinity Check)` | `1` | `mac` |
| `KEEP (Pool A VFA-DIET Core)` | `1` | `sfu` |
| `POOL B ONLY (No Kinetics)` | `1` | `metz` |
| `POOL B ONLY (Thermophilic)` | `3` | `mth, mthr, pth` |
| `VETO (Aerobic)` | `1` | `cgt` |
| `VETO (Misclassified Chain Elongator)` | `1` | `ckl` |
| `VETO (Obligate Aerobe)` | `1` | `ppu` |
| `VETO / NEGATIVE CONTROL` | `1` | `son` |

## 2. Pool / Disposition Changes (Stage 4 v1 → 109-DOI Workbook)

| Code | v1 Pool / Role | 109-DOI Decision | BSL | VFDB Strict (80/80) | Action for Stage 4 v2 |
|---|---|---|---|---:|---|
| `cgt` | `Pool_C` / `EXCLUDED_OR_CONTROL` | `VETO (Aerobic)` | `BSL-1` | `15` | CONFIRMED VETO (Pool C) |
| `ckl` | `Pool_A` / `OXIDISER` | `VETO (Misclassified Chain Elongator)` | `BSL-1` | `3` | **REMOVE FROM POOL A → EXCLUDED** |
| `dpr` | `Pool_A` / `OXIDISER` | `CAUTION (SRB Competition Risk)` | `BSL-1` | `0` | RETAIN IN POOL A (FLAG CAUTION: SRB/no-sulfate) |
| `dsy` | `Pool_A` / `OXIDISER` | `EXCLUDE (Off-Target Dechlorinator)` | `BSL-1` | `5` | **REMOVE FROM POOL A → EXCLUDED** |
| `gme` | `Pool_A` / `OXIDISER` | `KEEP (Pool A DIET Donor Core)` | `BSL-1` | `0` | UNCHANGED |
| `gsu` | `Pool_A` / `OXIDISER` | `KEEP (Pool A DIET / Ac Donor)` | `BSL-1` | `0` | UNCHANGED |
| `mac` | `Pool_A` / `METHANOGEN` | `KEEP (Pool A Salinity Check)` | `BSL-1` | `0` | RETAIN IN POOL A (FLAG NaCl 2–4 g/L opt) |
| `mba` | `Pool_A` / `METHANOGEN` | `KEEP (Pool A Core)` | `BSL-1` | `0` | UNCHANGED |
| `mbg` | `Pool_A` / `METHANOGEN` | `KEEP (Pool A MIET / H2 Sink)` | `BSL-1` | `0` | UNCHANGED |
| `mcj` | `Pool_A` / `METHANOGEN` | `KEEP (Pool A High-Affinity Ac)` | `BSL-1` | `0` | UNCHANGED |
| `metz` | `Pool_B` / `METHANOGEN` | `POOL B ONLY (No Kinetics)` | `BSL-1` | `0` | RETAIN IN POOL B (55 C) |
| `mfi` | `Pool_A` / `METHANOGEN` | `KEEP (MIET Benchmark / Competitor)` | `BSL-1` | `0` | UNCHANGED |
| `mhu` | `Pool_A` / `METHANOGEN` | `KEEP (Pool A MIET Partner)` | `BSL-1` | `0` | UNCHANGED |
| `mma` | `Pool_A` / `METHANOGEN` | `KEEP (Pool A Candidate)` | `BSL-1` | `0` | UNCHANGED |
| `mmp` | `Pool_A` / `METHANOGEN` | `EXCLUDE (Marine Salinity)` | `BSL-1` | `0` | **REMOVE FROM POOL A → EXCLUDED** |
| `mth` | `Pool_B` / `METHANOGEN` | `POOL B ONLY (Thermophilic)` | `BSL-1` | `0` | RETAIN IN POOL B (55 C) |
| `mthr` | `Pool_B` / `METHANOGEN` | `POOL B ONLY (Thermophilic)` | `BSL-1` | `0` | RETAIN IN POOL B (55 C) |
| `mvc` | `Pool_A` / `METHANOGEN` | `HOLD (Missing Kinetics)` | `BSL-1` | `0` | RETAIN IN POOL A (FLAG HOLD) |
| `pae` | `Pool_C` / `EXCLUDED_OR_CONTROL` | `HARD VETO (BSL-2 Pathogen)` | `BSL-2 (PATHOGEN)` | `408` | CONFIRMED HARD VETO (BSL-2 + VFDB) |
| `ppu` | `Pool_C` / `EXCLUDED_OR_CONTROL` | `VETO (Obligate Aerobe)` | `BSL-1 (HV1)` | `170` | CONFIRMED VETO (Pool C) |
| `pth` | `Pool_B` / `OXIDISER` | `POOL B ONLY (Thermophilic)` | `BSL-1` | `0` | RETAIN IN POOL B (55 C) |
| `rfr` | `EXCLUDED_TEMP_FAIL` / `EXCLUDED_OR_CONTROL` | `EXCLUDE (No AD DIET Evidence)` | `BSL-1` | `1` | CONFIRMED EXCLUDED (Tmax<35 C + no AD DIET) |
| `sat` | `Pool_A` / `OXIDISER` | `HOLD (Secondary Syntroph)` | `BSL-1` | `0` | RETAIN IN POOL A (FLAG HOLD) |
| `sfu` | `Pool_A` / `OXIDISER` | `KEEP (Pool A VFA-DIET Core)` | `BSL-1` | `0` | UNCHANGED |
| `smar` | `Pool_C` / `EXCLUDED_OR_CONTROL` | `HARD VETO (BSL-2 Pathogen)` | `BSL-2 (PATHOGEN)` | `52` | CONFIRMED HARD VETO (BSL-2 + VFDB) |
| `son` | `EXCLUDED_SUBSTRATE` / `EXCLUDED_OR_CONTROL` | `VETO / NEGATIVE CONTROL` | `BSL-1` | `8` | **RE-TAG → Pool_C (negative control)** |
| `swo` | `Pool_A` / `OXIDISER` | `KEEP (Pool A Butyrate Syntroph)` | `BSL-1` | `0` | UNCHANGED |

## 3. Major Kinetic Value Corrections (Methanogens: v1 vs. 109-DOI)

| Code | Param | Stage 4 v1 | 109-DOI Verified | Note |
|---|---|---|---|---|
| `mba` | H₂ `Km` / thr | `NA_NOT_REPORTED` / `2-10_typ` | **`9.700 uM` / `150.0 Pa`** | Westermann 1989 / Kaster 2011 |
| `mba` | Acetate `Km` | `3.0_Fusaro_ref` | **`4.60 mM`** | Derived Westermann 1989 (5 mM Krzycki 1985) |
| `mma` | H₂ thr | `2-10_typ` | **`120.0 Pa`** | 2025 preprint (120 ± 10 Pa) |
| `mma` | Acetate `Ks` | `3.0-5.0_genus_typ` | **`3.00 mM`** | Schmidt 1999 |
| `mcj` | Acetate `Ks` / thr | `0.86_acs_app` / `0.069` | **`1.20 mM` / `0.007 mM`** | GP-6 whole-cell Ks 1.20 (ACS Km 0.86); lower thr 0.007 |
| `mthr` | Acetate `Ks` / thr | `22.0_purified_Ack` / `0.700` | **`17.40 mM` / `0.220 mM`** | Whole-cell vs purified Ack |
| `mbg` | H₂ thr | `2-10_typ` | **`0.1 Pa`** | Lowest pure-culture H₂ threshold (MAB1) |
| `mfi` | H₂ `Km` / thr | `5.0-6.0_approx` / `2-10_typ` | **`0.386 uM` / `6.5 Pa`** | Infinite dilution (batch 6.0 uM) |
| `mhu` | H₂ `Ks` / thr | `5.0-6.0_approx` / `2-10_typ` | **`6.600 uM` / `9.5 Pa`** | Robinson & Tiedje 1984 |
| `mmp` | Formate `Kf` | `NA_NOT_REPORTED` | **`3.60 mM`** | Marine (excluded) |
| `mth` | H₂ `Ks` | `2-10_genus_typ` | **`8.500 uM`** | Lacks `fdhCAB` (no formate) |

## 4. Minor Reconciliation Notes

- **Nomenclature notes:** Workbook lists `mcj` as *M. concilii GP-6* (heterotypic synonym of GTDB/NCBI *Methanothrix soehngenii* used in Stage 1.7), `mfi` as *Mb9*, `mba` as *MS / 227 / Fusaro*. Stage 1.7 `canonical_organism_name` remains primary with workbook strain note preserved alongside.
- **`mba` H₂ threshold (`150 Pa`) & `mma` (`120 Pa`):** High `H2` thresholds explain why *Methanosarcina* relies on acetate or DIET at low `pH2` while `mbg` (`0.1 Pa`), `mfi` (`6.5 Pa`), and `mhu` (`9.5 Pa`) dominate MIET.
- **`mfi` & `mmp` & `mba` & `mma` diff-strain caution (from Stage 2.2):** Several literature kinetics come from sibling strains (e.g., `mba MS/227/Fusaro`, `mfi Mb9`, `mcj GP-6`); noted explicitly for transparency.
- **DOI integrity:** `0` missing cross-sheet DOI citations.
