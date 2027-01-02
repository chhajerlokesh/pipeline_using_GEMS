# Stage 5 — Steps 5.2 & 5.3: `CarveMe` vs. `gapseq 2.1.0` Head-to-Head Comparison

- **Generated (UTC):** `2026-12-31T11:23:47Z`
- **Scoring rubric (100 pts):** `15` mass balance + `10` charge balance + `10` formula coverage + `15` GPR% + `10` valid default growth + `5` zero ATP loop + `35` domain biology (**Archaea:** `MCR/MTR/Hdr` + `CoM/CoB/F420/H4MPT/MFR` + non-CPL `CH4`; **Bacteria:** donor exchanges + `M1/M2` core + gene coverage).

| Code | Domain | Tool | Status | Rxns | Mets | Genes | GPR% | Fcov% | Mbal% | Cbal% | `μ` (h⁻¹) | ATP loop | CH₄/nonCPL | MCR/MTR/Hdr | Cof | DonorEX | **Score** |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---|---|---|---:|
| `dpr` | `Bacteria` | `CarveMe_gramneg` | `OK` | `1696` | `1139` | `789` | `84.4%` | `100.0%` | `100.0%` | `79.8%` | `41.51191` | `CLEAN_ZERO` | `NO/NO` | `NO/YES/NO` | `0/5` | `3/6` | **`88.1`** |
| `dpr` | `Bacteria` | `gapseq_2.1.0` | `OK` | `1859` | `1648` | `493` | `76.6%` | `100.0%` | `100.0%` | `100.0%` | `0.30568` | `CLEAN_ZERO` | `YES/NO` | `NO/YES/YES` | `3/5` | `6/6` | **`93.5`** |
| `gsu` | `Bacteria` | `CarveMe_gramneg` | `OK` | `1527` | `1091` | `795` | `82.7%` | `100.0%` | `100.0%` | `81.5%` | `23.07427` | `CLEAN_ZERO` | `NO/NO` | `NO/YES/NO` | `0/5` | `6/6` | **`95.6`** |
| `gsu` | `Bacteria` | `gapseq_2.1.0` | `OK` | `1783` | `1592` | `532` | `82.6%` | `100.0%` | `100.0%` | `100.0%` | `0.61562` | `CLEAN_ZERO` | `YES/NO` | `NO/YES/YES` | `3/5` | `6/6` | **`95.0`** |
| `gsu` | `Bacteria` | `Published_iRM588_2006` | `OK` | `608` | `541` | `588` | `89.3%` | `0.0%` | `0.0%` | `0.0%` | `1000.00000` | `CLEAN_ZERO` | `NO/NO` | `NO/NO/NO` | `0/5` | `3/6` | **`38.3`** |
| `mbg` | `Archaea` | `CarveMe_archaea` | `OK` | `1057` | `748` | `498` | `75.8%` | `100.0%` | `100.0%` | `79.7%` | `32.47984` | `CLEAN_ZERO` | `NO/NO` | `NO/YES/NO` | `1/5` | `4/6` | **`68.0`** |
| `mbg` | `Archaea` | `gapseq_2.1.0` | `OK` | `1154` | `1065` | `353` | `73.3%` | `100.0%` | `100.0%` | `100.0%` | `0.07042` | `CLEAN_ZERO` | `YES/YES` | `YES/YES/YES` | `5/5` | `5/6` | **`96.0`** |
| `mcj` | `Archaea` | `CarveMe_archaea` | `OK` | `935` | `693` | `471` | `75.0%` | `100.0%` | `100.0%` | `80.4%` | `28.94708` | `LOOP_DETECTED` | `NO/NO` | `NO/NO/NO` | `1/5` | `6/6` | **`56.3`** |
| `mcj` | `Archaea` | `gapseq_2.1.0` | `OK` | `1061` | `1001` | `320` | `66.6%` | `100.0%` | `100.0%` | `100.0%` | `0.07092` | `CLEAN_ZERO` | `YES/YES` | `YES/YES/YES` | `5/5` | `5/6` | **`95.0`** |
| `metz` | `Archaea` | `CarveMe_archaea` | `OK` | `787` | `584` | `366` | `74.7%` | `100.0%` | `100.0%` | `79.9%` | `26.72155` | `CLEAN_ZERO` | `NO/NO` | `NO/NO/NO` | `1/5` | `3/6` | **`61.2`** |
| `metz` | `Archaea` | `gapseq_2.1.0` | `OK` | `980` | `924` | `306` | `77.4%` | `100.0%` | `100.0%` | `100.0%` | `0.12847` | `CLEAN_ZERO` | `YES/YES` | `YES/YES/YES` | `5/5` | `5/6` | **`96.6`** |
| `mfi` | `Archaea` | `CarveMe_archaea` | `OK` | `926` | `687` | `461` | `75.6%` | `100.0%` | `100.0%` | `80.0%` | `32.11889` | `CLEAN_ZERO` | `NO/NO` | `NO/YES/NO` | `1/5` | `4/6` | **`68.0`** |
| `mfi` | `Archaea` | `gapseq_2.1.0` | `OK` | `1114` | `1075` | `352` | `75.2%` | `100.0%` | `100.0%` | `100.0%` | `0.29592` | `CLEAN_ZERO` | `YES/YES` | `YES/YES/YES` | `5/5` | `5/6` | **`96.3`** |
| `mma` | `Archaea` | `CarveMe_archaea` | `OK` | `999` | `710` | `593` | `79.0%` | `100.0%` | `100.0%` | `82.4%` | `13.25019` | `CLEAN_ZERO` | `NO/NO` | `NO/NO/NO` | `1/5` | `2/6` | **`62.1`** |
| `mma` | `Archaea` | `gapseq_2.1.0` | `OK` | `1188` | `1092` | `473` | `79.6%` | `100.0%` | `99.8%` | `100.0%` | `0.15167` | `CLEAN_ZERO` | `YES/YES` | `YES/YES/YES` | `5/5` | `5/6` | **`96.9`** |
| `mthr` | `Archaea` | `CarveMe_archaea` | `OK` | `993` | `707` | `544` | `78.7%` | `100.0%` | `100.0%` | `82.7%` | `21.39688` | `LOOP_DETECTED` | `NO/NO` | `NO/NO/NO` | `1/5` | `3/6` | **`57.1`** |
| `mthr` | `Archaea` | `gapseq_2.1.0` | `OK` | `1171` | `1073` | `432` | `77.6%` | `100.0%` | `99.8%` | `100.0%` | `0.22329` | `CLEAN_ZERO` | `YES/YES` | `YES/YES/YES` | `5/5` | `5/6` | **`96.6`** |
| `mvc` | `Archaea` | `CarveMe_archaea` | `OK` | `1020` | `733` | `606` | `77.3%` | `100.0%` | `100.0%` | `82.2%` | `35.56257` | `LOOP_DETECTED` | `NO/NO` | `NO/NO/NO` | `1/5` | `3/6` | **`56.8`** |
| `mvc` | `Archaea` | `gapseq_2.1.0` | `OK` | `1196` | `1085` | `495` | `78.2%` | `100.0%` | `99.8%` | `100.0%` | `0.22329` | `CLEAN_ZERO` | `YES/YES` | `YES/YES/YES` | `5/5` | `5/6` | **`96.7`** |
| `pth` | `Bacteria` | `CarveMe_grampos` | `OK` | `1446` | `975` | `643` | `83.7%` | `100.0%` | `100.0%` | `77.1%` | `33.79175` | `CLEAN_ZERO` | `NO/NO` | `NO/NO/NO` | `0/5` | `4/6` | **`89.4`** |
| `pth` | `Bacteria` | `gapseq_2.1.0` | `OK` | `1671` | `1524` | `429` | `73.7%` | `100.0%` | `100.0%` | `100.0%` | `0.48348` | `CLEAN_ZERO` | `YES/NO` | `NO/YES/YES` | `2/5` | `6/6` | **`92.2`** |
| `sat` | `Bacteria` | `CarveMe_gramneg` | `OK` | `1576` | `1071` | `682` | `84.2%` | `100.0%` | `100.0%` | `80.5%` | `31.77800` | `CLEAN_ZERO` | `NO/NO` | `NO/NO/NO` | `0/5` | `5/6` | **`92.9`** |
| `sat` | `Bacteria` | `gapseq_2.1.0` | `OK` | `1595` | `1459` | `440` | `75.5%` | `100.0%` | `100.0%` | `100.0%` | `0.99271` | `CLEAN_ZERO` | `YES/NO` | `NO/YES/YES` | `2/5` | `6/6` | **`92.6`** |
| `swo` | `Bacteria` | `CarveMe_grampos` | `OK` | `1352` | `918` | `588` | `83.5%` | `100.0%` | `99.9%` | `76.7%` | `41.81369` | `CLEAN_ZERO` | `NO/NO` | `NO/YES/NO` | `0/5` | `4/6` | **`88.6`** |
| `swo` | `Bacteria` | `gapseq_2.1.0` | `OK` | `1508` | `1405` | `370` | `73.5%` | `100.0%` | `100.0%` | `100.0%` | `0.08886` | `CLEAN_ZERO` | `YES/NO` | `NO/YES/YES` | `2/5` | `6/6` | **`91.3`** |
