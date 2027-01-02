# Stage 5 — Step 5.1: Published GEM Retrieval & Verification (7 / 18 Active Strains)

- **Generated (UTC):** `2026-12-31T10:11:52Z`
- **Active Pool A+B strains (`Stage 4 v2`):** `18` (`7` Bacteria + `11` Archaea)
- **Strains with curated published GEMs (standardized to SBML L3 FBC v2):** **`7`** (`gme, gsu, mac, mba, mhu, mth, sfu`)
- **Strains routed to Steps 5.2/5.3 (`CarveMe` + `gapseq` head-to-head):** **`11`** (`dpr, mbg, mcj, metz, mfi, mma, mthr, mvc, pth, sat, swo`)

| Code | Pool | Candidate | Sel? | SBML | Rxns | Mets | Genes | GPR% | MassBal% | ChgBal% | Default `μ` (h⁻¹) | CH₄ EX / MCR / Cof | Strain Match |
|---|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| `gme` | `Pool_A` | `iAF987_BiGG` | **`YES`** | `L3V1` | `1285` | `1109` | `987` | `93.5%` | `100.0%` | `99.9%` | `0.04732` | `YES/NO/0/4` | `EXACT_GS15` |
| `gme` | `Pool_A` | `iAF987_BioModels_2022` | **`NO`** | `L3V1` | `1285` | `1109` | `0` | `0.0%` | `100.0%` | `99.9%` | `0.04732` | `YES/NO/0/4` | `EXACT_GS15` |
| `gme` | `Pool_A` | `iJS747_opencobra` | **`NO`** | `L3V1` | `705` | `698` | `730` | `94.9%` | `0.0%` | `0.0%` | `34.17266` | `NO/NO/0/4` | `WRONG_LOCUS_TAGS_GSU` |
| `gsu` | `Pool_A` | `iRM588_opencobra` | **`YES`** | `L3V1` | `608` | `541` | `588` | `89.3%` | `0.0%` | `0.0%` | `1000.00000` | `NO/NO/0/4` | `EXACT_PCA` |
| `gsu` | `Pool_A` | `iRM588_BioModels` | **`NO`** | `L3V1` | `608` | `541` | `588` | `89.3%` | `0.0%` | `0.0%` | `1000.00000` | `NO/NO/0/4` | `EXACT_PCA` |
| `sfu` | `Pool_A` | `iSfu648_Hamilton2015` | **`YES`** | `L2V1` | `851` | `895` | `822` | `92.2%` | `100.0%` | `100.0%` | `150.96153` | `NO/NO/3/4` | `EXACT_MPOB` |
| `mhu` | `Pool_A` | `iMhu428_Hamilton2015` | **`YES`** | `L2V1` | `720` | `639` | `447` | `72.6%` | `100.0%` | `97.8%` | `0.00000` | `YES/YES/4/4` | `EXACT_JF1` |
| `mba` | `Pool_A` | `iMG746_PhysiCelldFBA` | **`YES`** | `L3V1` | `816` | `718` | `750` | `82.9%` | `100.0%` | `100.0%` | `0.02076` | `YES/YES/4/4` | `DIFF_STRAIN_FUSARO_VS_MS` |
| `mba` | `Pool_A` | `iAF692_BiGG` | **`NO`** | `L3V1` | `690` | `628` | `692` | `82.1%` | `99.8%` | `100.0%` | `0.02678` | `YES/YES/4/4` | `DIFF_STRAIN_FUSARO_VS_MS` |
| `mac` | `Pool_A` | `iMB745_opencobra` | **`YES`** | `L3V1` | `825` | `715` | `745` | `83.2%` | `99.7%` | `100.0%` | `0.03094` | `YES/YES/4/4` | `EXACT_C2A` |
| `mac` | `Pool_A` | `iVS941_opencobra` | **`NO`** | `L3V1` | `774` | `777` | `0` | `0.0%` | `0.0%` | `0.0%` | `0.52338` | `YES/YES/4/4` | `EXACT_C2A_NO_GPR` |
| `mth` | `Pool_B` | `iMTD22IC_BioModels` | **`YES`** | `L3V1` | `619` | `555` | `526` | `83.8%` | `100.0%` | `100.0%` | `12.05871` | `YES/YES/4/4` | `EXACT_DELTA_H` |
