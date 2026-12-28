# Stage 2 — Step 2.2: Whole-Genome KO Assignment Summary (`KEGG link/ko` Mapper)

Produced KofamScan `-f mapper`-compatible (`locus_tag<TAB>KO_ID`) tables for all **27** genomes in `stages/02_capability/output/step02_ko_assignment/` (all raw responses cached offline in `stages/02_capability/raw-data/kegg_org_ko_cache/`).

> **Honest provenance note:** Used `https://rest.kegg.jp/link/ko/<org>` because KofamScan's full `profiles.tar.gz` (`1.57 GB`) downloads at only `~237 KB/s` (`~2 h`). **6 genomes** are different strains of the same species in KEGG (`dsy`, `mfi`, `mmp`, `mma`, `mba`, `cgt`) — flagged below for optional **KofamKOALA web / local KofamScan (`-f detail-tsv`)** follow-up to get exact sequence-level HMM scores on those 6.

| Code | Name | Domain | Strain match | Unique genes w/ KO | Unique KOs | Note |
|---|---|---|---|---:|---:|---|
| `cgt` | *Corynebacterium glutamicum* | `Bacteria` | `SAME_SPECIES_DIFF_STRAIN` | 1,613 | 1,345 | KEGG has R vs local FASTA ATCC 13032 |
| `ckl` | *Clostridium kluyveri* | `Bacteria` | `EXACT_OR_SYNONYM_STRAIN` | 1,938 | 1,376 | KEGG strain matches local FASTA deposit. |
| `dpr` | *Desulfobulbus propionicus* | `Bacteria` | `EXACT_OR_SYNONYM_STRAIN` | 1,833 | 1,424 | KEGG strain matches local FASTA deposit. |
| `dsy` | *Desulfitobacterium hafniense* | `Bacteria` | `SAME_SPECIES_DIFF_STRAIN` | 2,551 | 1,643 | KEGG has Y51 vs local FASTA DCB-2 |
| `gme` | *Geobacter metallireducens* | `Bacteria` | `EXACT_OR_SYNONYM_STRAIN` | 1,922 | 1,499 | KEGG strain matches local FASTA deposit. |
| `gsu` | *Geobacter sulfurreducens* | `Bacteria` | `EXACT_OR_SYNONYM_STRAIN` | 1,757 | 1,422 | KEGG strain matches local FASTA deposit. |
| `mac` | *Methanosarcina acetivorans* | `Archaea` | `EXACT_OR_SYNONYM_STRAIN` | 1,851 | 1,203 | KEGG strain matches local FASTA deposit. |
| `mba` | *Methanosarcina barkeri* | `Archaea` | `SAME_SPECIES_DIFF_STRAIN` | 1,652 | 1,163 | KEGG has Fusaro vs local FASTA MS |
| `mbg` | *Methanoculleus bourgensis* | `Archaea` | `EXACT_OR_SYNONYM_STRAIN` | 1,302 | 1,024 | KEGG strain matches local FASTA deposit. |
| `mcj` | *Methanothrix soehngenii* | `Archaea` | `EXACT_OR_SYNONYM_STRAIN` | 1,375 | 1,012 | KEGG strain matches local FASTA deposit. |
| `metz` | *Methanothermobacter sp. MT-2* | `Archaea` | `EXACT_OR_SYNONYM_STRAIN` | 1,020 | 920 | KEGG strain matches local FASTA deposit. |
| `mfi` | *Methanobacterium formicicum* | `Archaea` | `SAME_SPECIES_DIFF_STRAIN` | 1,249 | 1,018 | KEGG has DSM1535 vs local FASTA Mb9 |
| `mhu` | *Methanospirillum hungatei* | `Archaea` | `EXACT_OR_SYNONYM_STRAIN` | 1,509 | 1,074 | KEGG strain matches local FASTA deposit. |
| `mma` | *Methanosarcina mazei* | `Archaea` | `SAME_SPECIES_DIFF_STRAIN` | 1,637 | 1,172 | KEGG has Go1 vs local FASTA S-6 |
| `mmp` | *Methanococcus maripaludis* | `Archaea` | `SAME_SPECIES_DIFF_STRAIN` | 1,147 | 994 | KEGG has S2 vs local FASTA DSM 2067 |
| `mth` | *Methanothermobacter thermautotrophicus* | `Archaea` | `EXACT_OR_SYNONYM_STRAIN` | 1,102 | 967 | KEGG strain matches local FASTA deposit. |
| `mthr` | *Methanosarcina thermophila* | `Archaea` | `EXACT_OR_SYNONYM_STRAIN` | 1,371 | 1,097 | KEGG strain matches local FASTA deposit. |
| `mvc` | *Methanosarcina vacuolata* | `Archaea` | `EXACT_OR_SYNONYM_STRAIN` | 1,645 | 1,175 | KEGG strain matches local FASTA deposit. |
| `pae` | *Pseudomonas aeruginosa* | `Bacteria` | `EXACT_OR_SYNONYM_STRAIN` | 3,497 | 2,656 | KEGG strain matches local FASTA deposit. |
| `ppu` | *Pseudomonas putida* | `Bacteria` | `EXACT_OR_SYNONYM_STRAIN` | 3,137 | 2,360 | KEGG strain matches local FASTA deposit. |
| `pth` | *Pelotomaculum thermopropionicum* | `Bacteria` | `EXACT_OR_SYNONYM_STRAIN` | 1,614 | 1,254 | KEGG strain matches local FASTA deposit. |
| `rfr` | *Rhodoferax ferrireducens* | `Bacteria` | `EXACT_OR_SYNONYM_STRAIN` | 2,652 | 1,994 | KEGG strain matches local FASTA deposit. |
| `sat` | *Syntrophus aciditrophicus* | `Bacteria` | `EXACT_OR_SYNONYM_STRAIN` | 1,631 | 1,281 | KEGG strain matches local FASTA deposit. |
| `sfu` | *Syntrophobacter fumaroxidans* | `Bacteria` | `EXACT_OR_SYNONYM_STRAIN` | 2,038 | 1,462 | KEGG strain matches local FASTA deposit. |
| `smar` | *Serratia marcescens* | `Bacteria` | `EXACT_OR_SYNONYM_STRAIN` | 3,353 | 2,741 | KEGG strain matches local FASTA deposit. |
| `son` | *Shewanella oneidensis* | `Bacteria` | `EXACT_OR_SYNONYM_STRAIN` | 2,578 | 1,993 | KEGG strain matches local FASTA deposit. |
| `swo` | *Syntrophomonas wolfei* | `Bacteria` | `EXACT_OR_SYNONYM_STRAIN` | 1,442 | 1,122 | KEGG strain matches local FASTA deposit. |
