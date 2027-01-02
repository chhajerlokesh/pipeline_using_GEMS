# Stage 5 — Step 5.6: Cross-Namespace Diff (`CarveMe` BiGG vs. `gapseq` ModelSEED) & Stage 6 Curation To-Do List

- **Generated (UTC):** `2026-12-31T11:57:39Z`
- **ID mapping strategy:** EC numbers (4-digit), normalized reaction names, normalized locus tags, and the 15 key community exchange metabolites.
- **Final 18-model namespace breakdown:** **`10` ModelSEED**, **`7` BiGG**, **`1` KEGG (`sfu`)**.

## 1. Paired Overlap Table (`12` Strains)

| Code | Winner | Rxns (CM/GS) | EC (CM/GS/Shared, `J`) | Genes (CM/GS/Shared, `J`) | Key EX (CM/GS) | EX only in gapseq | EX only in CarveMe |
|---|---|---:|---|---|---|---|---|
| `dpr` | `gapseq_2.1.0` | `1696/1859` | `642/633/341 (0.365)` | `789/493/346 (0.370)` | `10/15/14/15` | `acetate,butyrate,ch4,propionate` | `none` |
| `gsu` | `CarveMe_gramneg` | `1527/1783` | `576/638/324 (0.364)` | `795/532/385 (0.409)` | `13/15/14/15` | `ch4` | `none` |
| `mbg` | `gapseq_2.1.0` | `1057/1154` | `499/362/186 (0.276)` | `498/353/221 (0.351)` | `9/15/13/15` | `acetate,ch4,ethanol,propionate` | `none` |
| `mcj` | `gapseq_2.1.0` | `935/1061` | `468/379/180 (0.270)` | `471/320/193 (0.323)` | `12/15/13/15` | `ch4,ethanol` | `butyrate` |
| `metz` | `gapseq_2.1.0` | `787/980` | `456/352/171 (0.268)` | `366/306/191 (0.397)` | `9/15/13/15` | `ch4,ethanol,formate,propionate` | `none` |
| `mfi` | `gapseq_2.1.0` | `926/1114` | `485/382/183 (0.268)` | `461/352/210 (0.348)` | `10/15/13/15` | `ch4,ethanol,propionate` | `none` |
| `mma` | `gapseq_2.1.0` | `999/1188` | `508/411/207 (0.291)` | `593/473/271 (0.341)` | `8/15/13/15` | `acetate,ch4,ethanol,formate,propionate` | `none` |
| `mthr` | `gapseq_2.1.0` | `993/1171` | `502/408/207 (0.294)` | `544/432/253 (0.350)` | `9/15/13/15` | `acetate,ch4,ethanol,propionate` | `none` |
| `mvc` | `gapseq_2.1.0` | `1020/1196` | `508/413/205 (0.286)` | `606/495/278 (0.338)` | `9/15/13/15` | `acetate,ch4,formate,propionate` | `none` |
| `pth` | `gapseq_2.1.0` | `1446/1671` | `582/571/309 (0.366)` | `643/429/314 (0.414)` | `11/15/14/15` | `butyrate,ch4,propionate` | `none` |
| `sat` | `CarveMe_gramneg` | `1576/1595` | `623/555/321 (0.375)` | `682/440/320 (0.399)` | `12/15/14/15` | `ch4,propionate` | `none` |
| `swo` | `gapseq_2.1.0` | `1352/1508` | `569/499/283 (0.361)` | `588/370/281 (0.415)` | `12/15/14/15` | `butyrate,ch4,propionate` | `hco3` |

## 2. Near-Tie Deep Dive (`gsu` & `sat`)

### `gsu` (`CarveMe` won narrowly by `<0.7` pts)
- **Exchanges only in `gapseq`:** `['ch4']` · **Only in `CarveMe`:** `none`
- **Sample ECs only in `gapseq` (up to 15):** `1.1.1.103, 1.1.1.119, 1.1.1.132, 1.1.1.133, 1.1.1.136, 1.1.1.22, 1.1.1.257, 1.1.1.262, 1.1.1.27, 1.1.1.271, 1.1.1.28, 1.1.1.298, 1.1.1.303, 1.1.1.306, 1.1.1.336`
- **Sample ECs only in `CarveMe` (up to 15):** `1.1.1.178, 1.1.1.188, 1.1.1.211, 1.1.1.26, 1.1.1.276, 1.1.1.282, 1.1.1.290, 1.1.1.299, 1.1.1.35, 1.1.1.36, 1.1.1.372, 1.1.1.381, 1.1.1.383, 1.1.1.71, 1.1.1.72`

### `sat` (`CarveMe` won narrowly by `<0.7` pts)
- **Exchanges only in `gapseq`:** `['ch4', 'propionate']` · **Only in `CarveMe`:** `none`
- **Sample ECs only in `gapseq` (up to 15):** `1.1.1.133, 1.1.1.136, 1.1.1.22, 1.1.1.259, 1.1.1.266, 1.1.1.27, 1.1.1.271, 1.1.1.286, 1.1.1.368, 1.1.1.399, 1.1.1.436, 1.1.1.55, 1.1.1.59, 1.1.1.83, 1.1.1.87`
- **Sample ECs only in `CarveMe` (up to 15):** `1.1.1.140, 1.1.1.169, 1.1.1.184, 1.1.1.202, 1.1.1.21, 1.1.1.215, 1.1.1.244, 1.1.1.26, 1.1.1.282, 1.1.1.290, 1.1.1.299, 1.1.1.303, 1.1.1.37, 1.1.1.383, 1.1.1.39`

## 3. Actionable Stage 6 Curation To-Do List

1. **Charge-balance repair (Stage 6.2):** **`gsu` (`81.5%` Cbal)** and **`sat` (`80.5%` Cbal)** (`CarveMe` drafts) — highest-priority charge repair targets (or optionally swap to `gapseq` `100%` Cbal copies saved in `step03_gapseq/`!).
2. **ATP energy-generating cycles (Stage 6.3):** **`mhu` (`iMhu428`)** and **`sfu` (`iSfu648`)** — both Hamilton 2015 models show `ATPM = 1000.0` with closed boundaries.
3. **Methanogen guild phenotype tuning (Stage 6.4–6.5):** block false `M5` acetate cleavage in hydrogenotrophs **`mbg`, `mfi`, `mth`**; evaluate `mthr` `H2` hydrogenase; open minimal medium bounds on **`mhu`** & tighten open bounds on **`mth`**, **`mac`**, **`sfu`**, **`gsu`**, **`sat`**.
4. **Cross-namespace harmonization (before Stage 8):** use `step06_exchange_id_map_18_models.tsv` (`10 ModelSEED + 7 BiGG + 1 KEGG`).
5. **Legacy zero-charge SBMLs & SId warnings (discovered in Step 5.7, repair in Stage 6.2):** **`mac` (`iMB745`, `715/715 charge=0`)** and **`mba` (`iMG746`, `718/718 charge=0`)** lack native metabolite charge annotations (COBRApy defaults all to `0`, making `Cbal` artificially appear `100%` and giving stored `Δcharge = +2` on `DIET_e_uptake` while canonical `Δcharge = 0`); also clear empty `SId` warnings (`'' is not a valid SBML 'SId'`) in **`mhu` (`iMhu428`)** and **`sfu` (`iSfu648`)**.
