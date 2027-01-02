# Stage 5 — Step 5.7: Extracellular Electron-Transfer (`DIET`) Bookkeeping

- **Generated (UTC):** `2026-12-31T11:59:24Z`
- **Explicit modelling assumption (PDF pp. 12–13):** `e_diet_e` / `e_diet_e0` (`charge = -1`, `formula = ""`) represents extracellular electron transfer inside FBA; it is **not** proof of biological conductivity (bench Measurement #5 required in Stage 12).
- **Stoichiometry:** Donors `NADH(c) -> NAD+(c) + H+(c) + 2 e_diet` · Acceptors `NAD+(c) + H+(c) + 2 e_diet -> NADH(c)` (strictly charge-balanced `Δcharge = 0`, electroneutral `ΔPMF = 0`).
- **Default bounds:** **`EX_e_diet = (0.0, 0.0)` (OFF!)** so baseline & MIET tests remain clean until DIET capacity sweeps in Stage 8/9/11.

| Code | Pool | DIET Role | Added Reactions | Charge Check | `ATPM` Before | `ATPM` After (OFF) | `ATPM` After (OPEN) | New Loop? | Basis |
|---|---|---|---|---|---:|---:|---:|---|---|
| `dpr` | `Pool_A` | **`DIET_DONOR_EXPORT`** | `DIET_e_export;EX_e_diet_e0` | `PASS_STORED_DELTA_0` | `0.0000` | `0.0000` | `0.0000` | **`NO`** | M6b=3/4 (Type IV pili / multiheme; SRB caution) |
| `gme` | `Pool_A` | **`DIET_DONOR_EXPORT`** | `DIET_e_export;EX_e_diet_e` | `PASS_STORED_DELTA_0` | `0.0000` | `0.0000` | `0.0000` | **`NO`** | M6b=4/4 (OmcB/OmcZ/OmcE/DHC2 + e-pili; canonical DIET donor) |
| `gsu` | `Pool_A` | **`DIET_DONOR_EXPORT`** | `DIET_e_export;EX_e_diet_e` | `PASS_STORED_DELTA_0` | `0.0000` | `0.0000` | `0.0000` | **`NO`** | M6b=3/4 (e-pili + OmcS/OmcZ; DIET partner) |
| `mac` | `Pool_A` | **`DIET_ACCEPTOR_UPTAKE`** | `DIET_e_uptake;EX_e_diet_e` | `CANONICAL_0_LEGACY_ALL_ZERO_CHARGES_STAGE6_2(stored=+2)` | `0.0000` | `0.0000` | `0.0000` | **`NO`** | MmcA / MHC outer-surface cyt DIET (Stage 4.5 proven) |
| `mba` | `Pool_A` | **`DIET_ACCEPTOR_UPTAKE`** | `DIET_e_uptake;EX_e_diet_e` | `CANONICAL_0_LEGACY_ALL_ZERO_CHARGES_STAGE6_2(stored=+2)` | `0.0000` | `0.0000` | `0.0000` | **`NO`** | Definitive DIET with G. metallireducens (Stage 4.5 proven) |
| `mbg` | `Pool_A` | **`MIET_ONLY_NO_DIET_EX`** | `none` | `NA` | `0.0000` | `0.0000` | `NA` | **`NO`** | Does not meet Stage 2.8 M6b strong EET (oxidiser) or Stage 4.5 DIET evidence (methanogen) |
| `mcj` | `Pool_A` | **`DIET_ACCEPTOR_UPTAKE`** | `DIET_e_uptake;EX_e_diet_e0` | `PASS_STORED_DELTA_0` | `0.0000` | `0.0000` | `0.0000` | **`NO`** | Genus Methanothrix/Methanosaeta DIET (Stage 4.5 proven) |
| `metz` | `Pool_B` | **`MIET_ONLY_NO_DIET_EX`** | `none` | `NA` | `0.0000` | `0.0000` | `NA` | **`NO`** | Does not meet Stage 2.8 M6b strong EET (oxidiser) or Stage 4.5 DIET evidence (methanogen) |
| `mfi` | `Pool_A` | **`MIET_ONLY_NO_DIET_EX`** | `none` | `NA` | `0.0000` | `0.0000` | `NA` | **`NO`** | Does not meet Stage 2.8 M6b strong EET (oxidiser) or Stage 4.5 DIET evidence (methanogen) |
| `mhu` | `Pool_A` | **`MIET_ONLY_NO_DIET_EX`** | `none` | `NA` | `1000.0000` | `1000.0000` | `NA` | **`NO`** | Does not meet Stage 2.8 M6b strong EET (oxidiser) or Stage 4.5 DIET evidence (methanogen) |
| `mma` | `Pool_A` | **`DIET_ACCEPTOR_UPTAKE`** | `DIET_e_uptake;EX_e_diet_e0` | `PASS_STORED_DELTA_0` | `0.0000` | `0.0000` | `0.0000` | **`NO`** | DIET + MIET (Stage 4.5 proven/AED) |
| `mth` | `Pool_B` | **`MIET_ONLY_NO_DIET_EX`** | `none` | `NA` | `0.0000` | `0.0000` | `NA` | **`NO`** | Does not meet Stage 2.8 M6b strong EET (oxidiser) or Stage 4.5 DIET evidence (methanogen) |
| `mthr` | `Pool_B` | **`DIET_ACCEPTOR_UPTAKE`** | `DIET_e_uptake;EX_e_diet_e0` | `PASS_STORED_DELTA_0` | `0.0000` | `0.0000` | `0.0000` | **`NO`** | Putative biochar-DIET (Stage 4.5 Pool B) |
| `mvc` | `Pool_A` | **`DIET_ACCEPTOR_UPTAKE`** | `DIET_e_uptake;EX_e_diet_e0` | `PASS_STORED_DELTA_0` | `0.0000` | `0.0000` | `0.0000` | **`NO`** | Putative GAC-DIET partner (Stage 4.5 HOLD) |
| `pth` | `Pool_B` | **`MIET_ONLY_NO_DIET_EX`** | `none` | `NA` | `0.0000` | `0.0000` | `NA` | **`NO`** | Does not meet Stage 2.8 M6b strong EET (oxidiser) or Stage 4.5 DIET evidence (methanogen) |
| `sat` | `Pool_A` | **`DIET_DONOR_EXPORT`** | `DIET_e_export;EX_e_diet_e` | `PASS_STORED_DELTA_0` | `0.0000` | `0.0000` | `0.0000` | **`NO`** | M6b=4/4 (octaheme cyt + PilA; note M2 gap, Stage 2.8) |
| `sfu` | `Pool_A` | **`DIET_DONOR_EXPORT`** | `DIET_e_export;EX_e_diet_e` | `PASS_STORED_DELTA_0` | `1000.0000` | `1000.0000` | `1000.0000` | **`NO`** | M6b=3/4 (multiheme/PilA; BEC-DIET enhanced) |
| `swo` | `Pool_A` | **`MIET_ONLY_NO_DIET_EX`** | `none` | `NA` | `0.0000` | `0.0000` | `NA` | **`NO`** | Does not meet Stage 2.8 M6b strong EET (oxidiser) or Stage 4.5 DIET evidence (methanogen) |

## Cross-Reference Addendum — Step 2.4u & Step 5.9 Remediation

- **Step 2.4u confirmation (zero DIET-wiring changes):** All `5` DIET donors (`gme, sat, dpr, gsu, sfu`) remain **`confirmed_annotated`** (`s_annot = 0.75–1.00`) after strict `E ≤ 1e-5` / `qcov ≥ 0.70` filtering (`6` weak hits rejected, `OmcZ` `GMET_RS04655` noted at `qcov = 0.54` cryo-EM core); `6` DIET acceptors (`mac, mba, mma, mcj, mvc, mthr`) remain wired from Stage 4.5 109-DOI literature; `7` MIET-only strains remain untouched; **`son`** remains vetoed in `Pool_C`.
- **Step 5.9 update (see `step09_remediated/step09_remediation_summary.md`):** In the remediated `18/18` SBML L3V1 FBCv2 set, **`mhu` and `sfu` ATP loops are now `0.0000`** (`gapseq 2.1.0` swaps), and **`mac` and `mba` stored `DIET_e_uptake ΔQ` are now `+0.0`** (`11/11` `ΔQ = +0.0`, `0` new ATP loops).
