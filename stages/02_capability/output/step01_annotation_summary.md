# Stage 2 — Step 2.1: Genome Annotation Summary (NCBI PGAP + Prodigal)

Downloaded official **NCBI PGAP / GenBank** annotations (`.faa`, `.gff3`, `.gbff`) for all 27 verified assemblies and paired them with **Prodigal** `.faa` calls from Stage 1 Step 1.3 (especially for the **12 Archaea** comparison required by PDF Step 2.1).

> **Provenance note:** Official NCBI PGAP covers both Bacteria and Archaea natively, avoiding Bakta's ~30–40 GB bacteria-centred database download. Final PGAP vs. Prodigal winner selection for the 12 Archaea is verified by marker count in Step 2.2.

| Code | Name | Domain | Source | PGAP proteins | Hypothetical (%) | Prodigal CDS | PGAP − Prodigal | GFF3 | GBFF |
|---|---|---|---|---:|---:|---:|---:|---|---|
| `cgt` | *Corynebacterium glutamicum* | `Bacteria` | `RefSeq_PGAP` | 2,941 | 16.6% | 3,071 | -130 | yes | yes |
| `ckl` | *Clostridium kluyveri* | `Bacteria` | `RefSeq_PGAP` | 3,794 | 15.2% | 3,973 | -179 | yes | yes |
| `dpr` | *Desulfobulbus propionicus* | `Bacteria` | `RefSeq_PGAP` | 3,319 | 13.9% | 3,332 | -13 | yes | yes |
| `dsy` | *Desulfitobacterium hafniense* | `Bacteria` | `RefSeq_PGAP` | 4,854 | 11.4% | 4,924 | -70 | yes | yes |
| `gme` | *Geobacter metallireducens* | `Bacteria` | `RefSeq_PGAP` | 3,521 | 12.2% | 3,595 | -74 | yes | yes |
| `gsu` | *Geobacter sulfurreducens* | `Bacteria` | `RefSeq_PGAP` | 3,375 | 10.1% | 3,417 | -42 | yes | yes |
| `mac` | *Methanosarcina acetivorans* | `Archaea` | `RefSeq_PGAP` | 4,627 | 23.4% | 4,884 | -257 | yes | yes |
| `mba` | *Methanosarcina barkeri* | `Archaea` | `RefSeq_PGAP` | 3,590 | 18.8% | 3,834 | -244 | yes | yes |
| `mbg` | *Methanoculleus bourgensis* | `Archaea` | `RefSeq_PGAP` | 2,629 | 16.4% | 2,674 | -45 | yes | yes |
| `mcj` | *Methanothrix soehngenii* | `Archaea` | `RefSeq_PGAP` | 2,889 | 20.8% | 3,049 | -160 | yes | yes |
| `metz` | *Methanothermobacter sp. MT-2* | `Archaea` | `GenBank` | 1,604 | 30.4% | 1,596 | +8 | yes | yes |
| `mfi` | *Methanobacterium formicicum* | `Archaea` | `RefSeq_PGAP` | 2,393 | 13.2% | 2,417 | -24 | yes | yes |
| `mhu` | *Methanospirillum hungatei* | `Archaea` | `RefSeq_PGAP` | 3,315 | 19.1% | 3,415 | -100 | yes | yes |
| `mma` | *Methanosarcina mazei* | `Archaea` | `RefSeq_PGAP` | 3,407 | 18.3% | 3,558 | -151 | yes | yes |
| `mmp` | *Methanococcus maripaludis* | `Archaea` | `RefSeq_PGAP` | 1,815 | 15.0% | 1,819 | -4 | yes | yes |
| `mth` | *Methanothermobacter thermautotrophicus* | `Archaea` | `RefSeq_PGAP` | 1,806 | 12.3% | 1,819 | -13 | yes | yes |
| `mthr` | *Methanosarcina thermophila* | `Archaea` | `RefSeq_PGAP` | 2,707 | 15.9% | 2,712 | -5 | yes | yes |
| `mvc` | *Methanosarcina vacuolata* | `Archaea` | `RefSeq_PGAP` | 3,587 | 18.2% | 3,737 | -150 | yes | yes |
| `pae` | *Pseudomonas aeruginosa* | `Bacteria` | `RefSeq_PGAP` | 5,572 | 40.5% | 5,681 | -109 | yes | yes |
| `ppu` | *Pseudomonas putida* | `Bacteria` | `RefSeq_PGAP` | 5,449 | 10.2% | 5,589 | -140 | yes | yes |
| `pth` | *Pelotomaculum thermopropionicum* | `Bacteria` | `RefSeq_PGAP` | 2,819 | 31.3% | 3,001 | -182 | yes | yes |
| `rfr` | *Rhodoferax ferrireducens* | `Bacteria` | `RefSeq_PGAP` | 4,539 | 12.3% | 4,580 | -41 | yes | yes |
| `sat` | *Syntrophus aciditrophicus* | `Bacteria` | `RefSeq_PGAP` | 2,838 | 14.5% | 2,931 | -93 | yes | yes |
| `sfu` | *Syntrophobacter fumaroxidans* | `Bacteria` | `RefSeq_PGAP` | 3,906 | 13.4% | 4,154 | -248 | yes | yes |
| `smar` | *Serratia marcescens* | `Bacteria` | `RefSeq_PGAP` | 4,939 | 6.5% | 4,889 | +50 | yes | yes |
| `son` | *Shewanella oneidensis* | `Bacteria` | `RefSeq_PGAP` | 4,214 | 9.6% | 4,595 | -381 | yes | yes |
| `swo` | *Syntrophomonas wolfei* | `Bacteria` | `RefSeq_PGAP` | 2,584 | 12.2% | 2,657 | -73 | yes | yes |

- **Bacteria (15):** 15/15 have PGAP `.faa`
- **Archaea (12):** 12/12 have PGAP `.faa` (all 12 also paired with Prodigal `.faa`)
- **Missing PGAP `.faa`:** `[]`
