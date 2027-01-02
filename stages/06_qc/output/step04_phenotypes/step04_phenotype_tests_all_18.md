# Stage 6 (GATE 1) — Step 6.4: Growth Phenotypes & Obligate Syntrophy Tests (`18 / 18` GEMs)

- **Generated (UTC):** `2026-12-31T18:23:18Z`
- **Models tested:** `stages/06_qc/output/step06_final_models/*.xml` (`18/18`, `100.00%` Mbal/Cbal, `0` EGCs, `0` `libsbml` errors)
- **Targeted curations applied (`27` edits):** logged in `stages/06_qc/output/step06_final_models/step04_05_curation_log.tsv` (`rxn05740_c0` glycogen in `mbg/mfi/mhu`, `rxn90001_c0` rev in `swo/sat`, closed glucose/methyl-sulfide/MTTL leaks, `mth` `FORt` closed, `mba/mcj` `DIET_e_uptake` re-wired to balanced `Fd_ox/Fd_red`).
- **Result:** **`100` PASS**, **`7` INFO/NOTE**, **`2` MISMATCH/GAP** out of **`109`** tests.

| Code | Domain | Test ID | Condition | Expected | `μ` (h⁻¹) | Net `CH₄` | Status | Missing EX | Basis |
|---|---|---|---|---|---:|---:|---|---|---|
| `dpr` | `Bacteria` | `DPR_PROP_NO_SINK` | propionate (no EA/sink) | `NO` | `0.00002` | `0.000` | **`PASS`** | `none` | No EA or sink -> cannot oxidize propionate |
| `dpr` | `Bacteria` | `DPR_PROP_SO4` | propionate + SO4 | `YES` | `0.04143` | `0.000` | **`PASS`** | `none` | SRB propionate oxidizer (M1, DSM 2032) |
| `dpr` | `Bacteria` | `DPR_PROP_DIET` | propionate + DIET e- | `YES_OR_SYNTH` | `0.04143` | `0.000` | **`PASS`** | `none` | Putative DIET donor w/ e- export (M6b=3/4) |
| `dpr` | `Bacteria` | `DPR_ETOH_SO4` | ethanol + SO4 | `YES` | `0.11549` | `0.000` | **`PASS`** | `none` | Ethanol + SO4 (lit mu~0.110 h-1, Stage 4.5) |
| `dpr` | `Bacteria` | `DPR_H2_ONLY` | H2/CO2 only (no EA) | `NO` | `0.00003` | `0.000` | **`PASS`** | `none` | Cannot grow on H2/CO2 alone w/o EA |
| `gme` | `Bacteria` | `GME_AC_NO_SINK` | acetate (no EA/sink) | `NO` | `0.00000` | `0.000` | **`PASS`** | `none` | Obligate respiratory donor; needs Fe3+/DIET |
| `gme` | `Bacteria` | `GME_AC_FE3` | acetate + Fe3+ | `YES` | `0.03675` | `0.000` | **`PASS`** | `none` | Canonical acetate + Fe(III) growth (Lovley 1988) |
| `gme` | `Bacteria` | `GME_ETOH_FE3` | ethanol + Fe3+ | `YES` | `0.06646` | `0.000` | **`PASS`** | `none` | Canonical ethanol + Fe(III) (lit mu~0.060 h-1) |
| `gme` | `Bacteria` | `GME_ETOH_DIET` | ethanol + DIET e- | `YES` | `0.00000` | `0.000` | **`MISMATCH_NO_GROWTH`** | `none` | Canonical DIET donor to Methanosarcina (Summers 2010) |
| `gme` | `Bacteria` | `GME_PROP_FE3` | propionate + Fe3+ | `YES` | `0.02611` | `0.000` | **`PASS`** | `none` | Literature propionate donor (Stage 4.4) |
| `gme` | `Bacteria` | `GME_BUT_FE3` | butyrate + Fe3+ | `YES` | `0.08001` | `0.000` | **`PASS`** | `none` | Literature butyrate donor (Stage 4.4) |
| `gme` | `Bacteria` | `GME_H2_FE3` | H2/CO2 + Fe3+ | `NO` | `0.00000` | `0.000` | **`PASS`** | `none` | G. metallireducens CANNOT use H2 (Stage 4.4/4.5) |
| `gsu` | `Bacteria` | `GSU_AC_NO_SINK` | acetate (no EA/sink) | `NO` | `0.00001` | `0.000` | **`PASS`** | `none` | Requires fumarate/Fe3+/DIET sink |
| `gsu` | `Bacteria` | `GSU_AC_FUM` | acetate + fumarate | `YES` | `0.44211` | `0.000` | **`PASS`** | `none` | Classic anaerobic acetate + fumarate growth |
| `gsu` | `Bacteria` | `GSU_AC_DIET` | acetate + DIET e- | `YES` | `0.00166` | `0.000` | **`PASS`** | `none` | DIET donor (Stage 4.5, M6b=3/4) |
| `gsu` | `Bacteria` | `GSU_FUM_SOLO` | fumarate only (ferm ctrl) | `YES_OR_SYNTH` | `0.44211` | `0.000` | **`PASS`** | `none` | gapseq gsu ferments fumarate alone (mu~0.137 control) |
| `gsu` | `Bacteria` | `GSU_PROP_FUM` | propionate + fumarate | `NO` | `0.50323` | `0.000` | **`NOTE_FUM_FERM_BG`** | `none` | Cannot oxidize propionate (Stage 4.4; compare GSU_FUM_SOLO) |
| `gsu` | `Bacteria` | `GSU_BUT_FUM` | butyrate + fumarate | `NO` | `0.44211` | `0.000` | **`NOTE_FUM_FERM_BG`** | `none` | Cannot oxidize butyrate (Stage 4.4; compare GSU_FUM_SOLO) |
| `gsu` | `Bacteria` | `GSU_ETOH_FUM` | ethanol + fumarate | `NO` | `0.55815` | `0.000` | **`MISMATCH_UNEXPECTED_GROWTH`** | `none` | Type strain PCA cannot use ethanol (Stage 4.5) |
| `pth` | `Bacteria` | `PTH_PROP_NO_SINK` | propionate (NO H2/e- sink) | `NO` | `0.00001` | `0.000` | **`PASS`** | `none` | MANDATORY PDF 6.4: obligate syntroph w/o sink MUST be 0 |
| `pth` | `Bacteria` | `PTH_PROP_H2SINK` | propionate + H2/for sink | `YES` | `0.00155` | `0.000` | **`PASS`** | `none` | Propionate oxidation with H2/formate sink (M1) |
| `pth` | `Bacteria` | `PTH_FUM_SOLO` | fumarate (solo ferment.) | `YES` | `0.13276` | `0.000` | **`PASS`** | `none` | Axenic fumarate growth (lit mu~0.076 h-1, Stage 4.5) |
| `pth` | `Bacteria` | `PTH_BUT_H2SINK` | butyrate + H2/for sink | `NO` | `0.00002` | `0.000` | **`PASS`** | `none` | Does not oxidize butyrate (Stage 4.4) |
| `sat` | `Bacteria` | `SAT_BUT_NO_SINK` | butyrate (NO H2/e- sink) | `NO` | `0.00002` | `0.000` | **`PASS`** | `none` | MANDATORY PDF 6.4: obligate syntroph w/o sink MUST be 0 |
| `sat` | `Bacteria` | `SAT_BUT_H2SINK` | butyrate + H2/for sink | `YES` | `0.00232` | `0.000` | **`PASS`** | `none` | Syntrophic butyrate oxidizer (rxn90001 rev; M2 gap note) |
| `sat` | `Bacteria` | `SAT_BUT_DIET` | butyrate + DIET e- | `YES_OR_SYNTH` | `0.00232` | `0.000` | **`PASS`** | `none` | Putative DIET donor check (M6b=4/4) |
| `sat` | `Bacteria` | `SAT_CROT_SOLO` | crotonate (solo ferment.) | `YES` | `0.00182` | `0.000` | **`PASS`** | `crotonate` | Axenic crotonate growth (lit mu=0.025 h-1, Stage 4.5) |
| `sat` | `Bacteria` | `SAT_PROP_H2SINK` | propionate + H2/for sink | `NO` | `0.00002` | `0.000` | **`PASS`** | `none` | Cannot oxidize propionate (Stage 4.4) |
| `sfu` | `Bacteria` | `SFU_PROP_NO_SINK` | propionate (NO H2/e- sink) | `NO` | `0.00003` | `0.000` | **`PASS`** | `none` | MANDATORY PDF 6.4: obligate syntroph w/o sink MUST be 0 |
| `sfu` | `Bacteria` | `SFU_PROP_H2SINK` | propionate + H2/for sink | `YES` | `0.04177` | `0.000` | **`PASS`** | `none` | Syntrophic propionate oxidizer (M1, formate/H2 IET) |
| `sfu` | `Bacteria` | `SFU_PROP_DIET` | propionate + DIET e- | `YES` | `0.04177` | `0.000` | **`PASS`** | `none` | BEC-DIET enhanced propionate donor (Stage 4.5) |
| `sfu` | `Bacteria` | `SFU_FUM_SOLO` | fumarate (solo ferment.) | `YES` | `0.17758` | `0.000` | **`PASS`** | `none` | Axenic fumarate growth (MPOB) |
| `sfu` | `Bacteria` | `SFU_BUT_H2SINK` | butyrate + H2/for sink | `NO` | `0.00005` | `0.000` | **`PASS`** | `none` | Cannot oxidize butyrate (Stage 4.4) |
| `swo` | `Bacteria` | `SWO_BUT_NO_SINK` | butyrate (NO H2/e- sink) | `NO` | `0.00000` | `0.000` | **`PASS`** | `none` | MANDATORY PDF 6.4: obligate syntroph w/o sink MUST be 0 |
| `swo` | `Bacteria` | `SWO_BUT_H2SINK` | butyrate + H2/for sink | `YES` | `0.00028` | `0.000` | **`PASS`** | `none` | Classic obligate butyrate syntroph (rxn90001 rev, M2) |
| `swo` | `Bacteria` | `SWO_PROP_H2SINK` | propionate + H2/for sink | `NO` | `0.00000` | `0.000` | **`PASS`** | `none` | Cannot oxidize propionate (Stage 4.4) |
| `swo` | `Bacteria` | `SWO_ETOH_H2SINK` | ethanol + H2/for sink | `NO` | `0.00000` | `0.000` | **`PASS`** | `none` | No alcohols (Stage 4.5) |
| `mac` | `Archaea` | `MAC_NEG_PROP` | propionate only (neg ctrl) | `NO` | `0.00000` | `0.000` | **`PASS`** | `propionate` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mac` | `Archaea` | `MAC_NEG_BUTY` | butyrate only (neg ctrl) | `NO` | `0.00000` | `0.000` | **`PASS`** | `butyrate` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mac` | `Archaea` | `MAC_NEG_ETHA` | ethanol only (neg ctrl) | `NO` | `0.00000` | `0.000` | **`PASS`** | `ethanol` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mac` | `Archaea` | `MAC_M4_H2_CO2` | H2/CO2 (+0.2 Ac biosynth.) | `NO` | `0.00000` | `0.000` | **`PASS`** | `none` | Guild=M5_ACETOCLAST_NO_H2 (Stage 4.5 109-DOI; mthr native lb=0, forced=NA) |
| `mac` | `Archaea` | `MAC_M5_AC` | acetate (M5) | `YES` | `0.09931` | `20.125` | **`PASS`** | `none` | Guild=M5_ACETOCLAST_NO_H2 (Stage 4.5 109-DOI) |
| `mac` | `Archaea` | `MAC_FORMATE` | formate | `NO` | `0.00000` | `0.000` | **`PASS`** | `none` | fdhCAB test (mth FORt closed; Methanosarcina gapseq FDH note) |
| `mac` | `Archaea` | `MAC_DIET_E` | CO2 + DIET e- (-80) | `YES` | `0.00000` | `10.125` | **`PASS`** | `none` | DIET acceptor e- -> CH4 (Y_theo=0.125) |
| `mba` | `Archaea` | `MBA_NEG_PROP` | propionate only (neg ctrl) | `NO` | `0.00000` | `0.000` | **`PASS`** | `propionate` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mba` | `Archaea` | `MBA_NEG_BUTY` | butyrate only (neg ctrl) | `NO` | `0.00000` | `0.000` | **`PASS`** | `butyrate` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mba` | `Archaea` | `MBA_NEG_ETHA` | ethanol only (neg ctrl) | `NO` | `0.00000` | `0.000` | **`PASS`** | `ethanol` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mba` | `Archaea` | `MBA_M4_H2_CO2` | H2/CO2 (+0.2 Ac biosynth.) | `YES` | `0.04189` | `10.200` | **`PASS`** | `none` | Guild=M4_M5_MIXOTROPH (Stage 4.5 109-DOI; mthr native lb=0, forced=NA) |
| `mba` | `Archaea` | `MBA_M5_AC` | acetate (M5) | `YES` | `0.09639` | `20.000` | **`PASS`** | `none` | Guild=M4_M5_MIXOTROPH (Stage 4.5 109-DOI) |
| `mba` | `Archaea` | `MBA_FORMATE` | formate | `NO` | `0.00000` | `0.000` | **`PASS`** | `none` | fdhCAB test (mth FORt closed; Methanosarcina gapseq FDH note) |
| `mba` | `Archaea` | `MBA_DIET_E` | CO2 + DIET e- (-80) | `YES` | `0.00000` | `10.000` | **`PASS`** | `none` | DIET acceptor e- -> CH4 (Y_theo=0.125) |
| `mbg` | `Archaea` | `MBG_NEG_PROP` | propionate only (neg ctrl) | `NO` | `0.00000` | `0.000` | **`PASS`** | `none` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mbg` | `Archaea` | `MBG_NEG_BUTY` | butyrate only (neg ctrl) | `NO` | `0.00000` | `0.000` | **`PASS`** | `butyrate` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mbg` | `Archaea` | `MBG_NEG_ETHA` | ethanol only (neg ctrl) | `NO` | `0.00000` | `0.000` | **`PASS`** | `none` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mbg` | `Archaea` | `MBG_M4_H2_CO2` | H2/CO2 (+0.2 Ac biosynth.) | `YES` | `0.02205` | `10.037` | **`PASS`** | `none` | Guild=M4_HYDROGENOTROPH (Stage 4.5 109-DOI; mthr native lb=0, forced=NA) |
| `mbg` | `Archaea` | `MBG_M5_AC` | acetate (M5) | `NO` | `0.00206` | `0.046` | **`PASS`** | `none` | Guild=M4_HYDROGENOTROPH (Stage 4.5 109-DOI) |
| `mbg` | `Archaea` | `MBG_FORMATE` | formate | `YES` | `0.00000` | `10.000` | **`PASS`** | `none` | fdhCAB test (mth FORt closed; Methanosarcina gapseq FDH note) |
| `mcj` | `Archaea` | `MCJ_NEG_PROP` | propionate only (neg ctrl) | `NO` | `0.00003` | `0.000` | **`PASS`** | `none` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mcj` | `Archaea` | `MCJ_NEG_BUTY` | butyrate only (neg ctrl) | `NO` | `0.00003` | `0.000` | **`PASS`** | `butyrate` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mcj` | `Archaea` | `MCJ_NEG_ETHA` | ethanol only (neg ctrl) | `NO` | `0.00003` | `0.000` | **`PASS`** | `none` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mcj` | `Archaea` | `MCJ_M4_H2_CO2` | H2/CO2 (+0.2 Ac biosynth.) | `NO` | `0.00337` | `0.090` | **`PASS`** | `none` | Guild=M5_OBLIGATE_ACETOCLAST (Stage 4.5 109-DOI; mthr native lb=0, forced=NA) |
| `mcj` | `Archaea` | `MCJ_M5_AC` | acetate (M5) | `YES` | `0.12304` | `20.000` | **`PASS`** | `none` | Guild=M5_OBLIGATE_ACETOCLAST (Stage 4.5 109-DOI) |
| `mcj` | `Archaea` | `MCJ_FORMATE` | formate | `NO` | `0.18507` | `8.090` | **`NOTE_GAPFILL_FDH_ACTIVE`** | `none` | fdhCAB test (mth FORt closed; Methanosarcina gapseq FDH note) |
| `mcj` | `Archaea` | `MCJ_DIET_E` | CO2 + DIET e- (-80) | `YES` | `0.00000` | `10.000` | **`PASS`** | `none` | DIET acceptor e- -> CH4 (Y_theo=0.125) |
| `metz` | `Archaea` | `METZ_NEG_PROP` | propionate only (neg ctrl) | `NO` | `0.00002` | `0.000` | **`PASS`** | `none` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `metz` | `Archaea` | `METZ_NEG_BUTY` | butyrate only (neg ctrl) | `NO` | `0.00002` | `0.000` | **`PASS`** | `butyrate` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `metz` | `Archaea` | `METZ_NEG_ETHA` | ethanol only (neg ctrl) | `NO` | `0.00002` | `0.000` | **`PASS`** | `none` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `metz` | `Archaea` | `METZ_M4_H2_CO2` | H2/CO2 (+0.2 Ac biosynth.) | `YES` | `0.05855` | `10.200` | **`PASS`** | `none` | Guild=M4_HYDROGENOTROPH_AC_ASSIM (Stage 4.5 109-DOI; mthr native lb=0, forced=NA) |
| `metz` | `Archaea` | `METZ_M5_AC` | acetate (M5) | `NO` | `0.00184` | `0.054` | **`PASS`** | `none` | Guild=M4_HYDROGENOTROPH_AC_ASSIM (Stage 4.5 109-DOI) |
| `metz` | `Archaea` | `METZ_FORMATE` | formate | `CHECK_NR` | `0.27651` | `10.000` | **`INFO_YES`** | `none` | fdhCAB test (mth FORt closed; Methanosarcina gapseq FDH note) |
| `mfi` | `Archaea` | `MFI_NEG_PROP` | propionate only (neg ctrl) | `NO` | `0.00000` | `0.000` | **`PASS`** | `none` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mfi` | `Archaea` | `MFI_NEG_BUTY` | butyrate only (neg ctrl) | `NO` | `0.00000` | `0.000` | **`PASS`** | `butyrate` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mfi` | `Archaea` | `MFI_NEG_ETHA` | ethanol only (neg ctrl) | `NO` | `0.00000` | `0.000` | **`PASS`** | `none` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mfi` | `Archaea` | `MFI_M4_H2_CO2` | H2/CO2 (+0.2 Ac biosynth.) | `YES` | `0.06234` | `10.200` | **`PASS`** | `none` | Guild=M4_HYDROGENOTROPH (Stage 4.5 109-DOI; mthr native lb=0, forced=NA) |
| `mfi` | `Archaea` | `MFI_M5_AC` | acetate (M5) | `NO` | `0.00309` | `0.025` | **`PASS`** | `none` | Guild=M4_HYDROGENOTROPH (Stage 4.5 109-DOI) |
| `mfi` | `Archaea` | `MFI_FORMATE` | formate | `YES` | `0.28336` | `10.000` | **`PASS`** | `none` | fdhCAB test (mth FORt closed; Methanosarcina gapseq FDH note) |
| `mhu` | `Archaea` | `MHU_NEG_PROP` | propionate only (neg ctrl) | `NO` | `0.00004` | `0.000` | **`PASS`** | `none` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mhu` | `Archaea` | `MHU_NEG_BUTY` | butyrate only (neg ctrl) | `NO` | `0.00004` | `0.000` | **`PASS`** | `butyrate` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mhu` | `Archaea` | `MHU_NEG_ETHA` | ethanol only (neg ctrl) | `NO` | `0.00004` | `0.000` | **`PASS`** | `none` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mhu` | `Archaea` | `MHU_M4_H2_CO2` | H2/CO2 (+0.2 Ac biosynth.) | `YES` | `0.06842` | `10.025` | **`PASS`** | `none` | Guild=M4_HYDROGENOTROPH (Stage 4.5 109-DOI; mthr native lb=0, forced=NA) |
| `mhu` | `Archaea` | `MHU_M5_AC` | acetate (M5) | `NO` | `0.00428` | `0.068` | **`PASS`** | `none` | Guild=M4_HYDROGENOTROPH (Stage 4.5 109-DOI) |
| `mhu` | `Archaea` | `MHU_FORMATE` | formate | `YES` | `0.06717` | `10.000` | **`PASS`** | `none` | fdhCAB test (mth FORt closed; Methanosarcina gapseq FDH note) |
| `mma` | `Archaea` | `MMA_NEG_PROP` | propionate only (neg ctrl) | `NO` | `0.00002` | `0.000` | **`PASS`** | `none` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mma` | `Archaea` | `MMA_NEG_BUTY` | butyrate only (neg ctrl) | `NO` | `0.00002` | `0.000` | **`PASS`** | `butyrate` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mma` | `Archaea` | `MMA_NEG_ETHA` | ethanol only (neg ctrl) | `NO` | `0.00002` | `0.000` | **`PASS`** | `none` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mma` | `Archaea` | `MMA_M4_H2_CO2` | H2/CO2 (+0.2 Ac biosynth.) | `YES` | `0.05509` | `10.200` | **`PASS`** | `none` | Guild=M4_M5_MIXOTROPH (Stage 4.5 109-DOI; mthr native lb=0, forced=NA) |
| `mma` | `Archaea` | `MMA_M5_AC` | acetate (M5) | `YES` | `0.10488` | `20.000` | **`PASS`** | `none` | Guild=M4_M5_MIXOTROPH (Stage 4.5 109-DOI) |
| `mma` | `Archaea` | `MMA_FORMATE` | formate | `NO` | `0.22329` | `10.000` | **`NOTE_GAPFILL_FDH_ACTIVE`** | `none` | fdhCAB test (mth FORt closed; Methanosarcina gapseq FDH note) |
| `mma` | `Archaea` | `MMA_DIET_E` | CO2 + DIET e- (-80) | `YES` | `0.00000` | `10.000` | **`PASS`** | `none` | DIET acceptor e- -> CH4 (Y_theo=0.125) |
| `mth` | `Archaea` | `MTH_NEG_PROP` | propionate only (neg ctrl) | `NO` | `0.00001` | `0.000` | **`PASS`** | `none` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mth` | `Archaea` | `MTH_NEG_BUTY` | butyrate only (neg ctrl) | `NO` | `0.00001` | `0.000` | **`PASS`** | `butyrate` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mth` | `Archaea` | `MTH_NEG_ETHA` | ethanol only (neg ctrl) | `NO` | `0.00001` | `0.000` | **`PASS`** | `ethanol` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mth` | `Archaea` | `MTH_M4_H2_CO2` | H2/CO2 (+0.2 Ac biosynth.) | `YES` | `0.06528` | `10.000` | **`PASS`** | `none` | Guild=M4_HYDROGENOTROPH_NO_FDHC (Stage 4.5 109-DOI; mthr native lb=0, forced=NA) |
| `mth` | `Archaea` | `MTH_M5_AC` | acetate (M5) | `NO` | `0.00076` | `0.025` | **`PASS`** | `none` | Guild=M4_HYDROGENOTROPH_NO_FDHC (Stage 4.5 109-DOI) |
| `mth` | `Archaea` | `MTH_FORMATE` | formate | `NO` | `0.00076` | `0.000` | **`PASS`** | `none` | fdhCAB test (mth FORt closed; Methanosarcina gapseq FDH note) |
| `mthr` | `Archaea` | `MTHR_NEG_PROP` | propionate only (neg ctrl) | `NO` | `0.00002` | `0.000` | **`PASS`** | `none` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mthr` | `Archaea` | `MTHR_NEG_BUTY` | butyrate only (neg ctrl) | `NO` | `0.00002` | `0.000` | **`PASS`** | `butyrate` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mthr` | `Archaea` | `MTHR_NEG_ETHA` | ethanol only (neg ctrl) | `NO` | `0.00002` | `0.000` | **`PASS`** | `none` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mthr` | `Archaea` | `MTHR_M4_H2_CO2` | H2/CO2 (+0.2 Ac biosynth.) | `NO` | `0.00196` | `0.000` | **`PASS`** | `none` | Guild=M5_ACETOCLAST_NO_H2 (Stage 4.5 109-DOI; mthr native lb=0, forced=10.00) |
| `mthr` | `Archaea` | `MTHR_M5_AC` | acetate (M5) | `YES` | `0.11558` | `20.000` | **`PASS`** | `none` | Guild=M5_ACETOCLAST_NO_H2 (Stage 4.5 109-DOI) |
| `mthr` | `Archaea` | `MTHR_FORMATE` | formate | `NO` | `0.22329` | `10.000` | **`NOTE_GAPFILL_FDH_ACTIVE`** | `none` | fdhCAB test (mth FORt closed; Methanosarcina gapseq FDH note) |
| `mthr` | `Archaea` | `MTHR_DIET_E` | CO2 + DIET e- (-80) | `YES` | `0.00000` | `10.000` | **`PASS`** | `none` | DIET acceptor e- -> CH4 (Y_theo=0.125) |
| `mvc` | `Archaea` | `MVC_NEG_PROP` | propionate only (neg ctrl) | `NO` | `0.00002` | `0.000` | **`PASS`** | `none` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mvc` | `Archaea` | `MVC_NEG_BUTY` | butyrate only (neg ctrl) | `NO` | `0.00002` | `0.000` | **`PASS`** | `butyrate` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mvc` | `Archaea` | `MVC_NEG_ETHA` | ethanol only (neg ctrl) | `NO` | `0.00002` | `0.000` | **`PASS`** | `none` | Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4) |
| `mvc` | `Archaea` | `MVC_M4_H2_CO2` | H2/CO2 (+0.2 Ac biosynth.) | `YES` | `0.06125` | `10.200` | **`PASS`** | `none` | Guild=M4_M5_MIXOTROPH (Stage 4.5 109-DOI; mthr native lb=0, forced=NA) |
| `mvc` | `Archaea` | `MVC_M5_AC` | acetate (M5) | `YES` | `0.11612` | `20.000` | **`PASS`** | `none` | Guild=M4_M5_MIXOTROPH (Stage 4.5 109-DOI) |
| `mvc` | `Archaea` | `MVC_FORMATE` | formate | `NO` | `0.22329` | `10.000` | **`NOTE_GAPFILL_FDH_ACTIVE`** | `none` | fdhCAB test (mth FORt closed; Methanosarcina gapseq FDH note) |
| `mvc` | `Archaea` | `MVC_DIET_E` | CO2 + DIET e- (-80) | `YES` | `0.00000` | `10.000` | **`PASS`** | `none` | DIET acceptor e- -> CH4 (Y_theo=0.125) |
