# Stage 1 — Step 1.1: Genome Inventory & Exact Assembly Statistics

Computed directly from all **27** FASTA files (`36` total contigs) in `stages/01_genomes/raw-data/genome_data/` using stdlib Python.

> **Note:** These are exact single-pass FASTA metrics (equivalent to `seqkit stats` + N50/L50/GC/N-count). Official **QUAST (Step 1.2)** and **CheckM2 (Step 1.3)** outputs are pending tool execution (Docker Desktop daemon or Galaxy/conda).

| Code | File | Accession | Organism / strain (FASTA header) | Contigs | Size (Mb) | N50 (bp) | GC (%) | N's | Flags |
|---|---|---|---|---:|---:|---:|---:|---:|---|
| `cgt` | `cgt_genome.fna` | `BA000036.3` | Corynebacterium glutamicum ATCC 13032 DNA | 1 | 3.309 | 3,309,401 | 53.81 | 0 | none |
| `ckl` | `ckl_genome.fna` | `CP000673.1` | Clostridium kluyveri DSM 555 | 2 | 4.024 | 3,964,618 | 32.04 | 0 | none |
| `dpr` | `dpr_genome.fna` | `CP002364.1` | Desulfobulbus propionicus DSM 2032 | 1 | 3.852 | 3,851,869 | 58.93 | 0 | none |
| `dsy` | `dsy_genome.fna` | `CP001336.1` | Desulfitobacterium hafniense DCB-2 | 1 | 5.279 | 5,279,134 | 47.54 | 0 | none |
| `gme` | `gme_genome.fna` | `CP000148.1` | Geobacter metallireducens GS-15 | 2 | 4.011 | 3,997,420 | 59.49 | 0 | none |
| `gsu` | `gsu_genome.fna` | `AE017180.2` | Geobacter sulfurreducens PCA | 1 | 3.814 | 3,814,128 | 60.94 | 0 | none |
| `mac` | `mac_genome.fna` | `AE010299.1` | Methanosarcina acetivorans str. C2A | 1 | 5.751 | 5,751,492 | 42.68 | 0 | none |
| `mba` | `mba_genome.fna` | `CP009528.1` | Methanosarcina barkeri MS | 2 | 4.575 | 4,533,209 | 39.19 | 0 | none |
| `mbg` | `mbg_genome.fna` | `HE964772.2` | Methanoculleus bourgensis MS2T | 1 | 2.790 | 2,789,774 | 60.64 | 0 | none |
| `mcj` | `mcj_genome.fna` | `CP002565.1` | Methanosaeta concilii GP-6 | 2 | 3.027 | 3,008,626 | 50.99 | 0 | name_mismatch:list='Methanothrix soehngenii' vs fasta='Methanosaeta concilii GP-6' |
| `metz` | `metz_genome.fna` | `AP017647.1` | Methanothermobacter sp. MT-2 DNA | 1 | 1.523 | 1,522,738 | 39.78 | 0 | none |
| `mfi` | `mfi_genome.fna` | `LN734822.1` | Methanobacterium formicicum genome assembly isolate Mb9 | 1 | 2.495 | 2,494,510 | 41.14 | 0 | none |
| `mhu` | `mhu_genome.fna` | `CP000254.1` | Methanospirillum hungatei JF-1 | 1 | 3.545 | 3,544,738 | 45.15 | 0 | none |
| `mma` | `mma_genome.fna` | `CP009512.1` | Methanosarcina mazei S-6 | 1 | 4.143 | 4,142,816 | 41.42 | 0 | none |
| `mmp` | `mmp_genome.fna` | `CP026606.1` | Methanococcus maripaludis strain DSM 2067 | 1 | 1.715 | 1,714,918 | 32.92 | 0 | none |
| `mth` | `mth_genome.fna` | `CP064324.1` | Methanothermobacter thermautotrophicus strain Delta H | 1 | 1.751 | 1,751,429 | 49.56 | 0 | none |
| `mthr` | `mthr_genome.fna` | `CP009501.1` | Methanosarcina thermophila TM-1 | 1 | 3.127 | 3,127,379 | 41.15 | 0 | name_mismatch:list='Methanosarcina thermophile' vs fasta='Methanosarcina thermophila TM-1'; contains_ambig:2 |
| `mvc` | `mvc_genome.fna` | `CP009520.1` | Methanosarcina vacuolata Z-761 | 2 | 4.564 | 4,505,752 | 39.71 | 0 | none |
| `pae` | `pae_genome.fna` | `AE004091.2` | Pseudomonas aeruginosa PAO1 | 1 | 6.264 | 6,264,404 | 66.56 | 0 | none |
| `ppu` | `ppu_genome.fna` | `CP169744.1` | Pseudomonas putida KT2440 | 1 | 6.185 | 6,185,132 | 61.52 | 0 | none |
| `pth` | `pth_genome.fna` | `AP009389.1` | Pelotomaculum thermopropionicum SI DNA | 1 | 3.025 | 3,025,375 | 52.96 | 0 | none |
| `rfr` | `refr_genome.fna` | `CP000267.1` | Rhodoferax ferrireducens T118 | 2 | 4.970 | 4,712,337 | 59.60 | 0 | file_code_mapped:refr->rfr; name_mismatch:list='Rhodoferax ferriducens' vs fasta='Rhodoferax ferrireducens T118' |
| `sat` | `sat_genome.fna` | `CP000252.1` | Syntrophus aciditrophicus SB | 1 | 3.179 | 3,179,300 | 51.46 | 0 | none |
| `sfu` | `sfu_genome.fna` | `CP000478.1` | Syntrophobacter fumaroxidans MPOB | 1 | 4.990 | 4,990,251 | 59.95 | 0 | none |
| `smar` | `smar_genome.fna` | `AP013063.1` | Serratia marcescens SM39 DNA | 3 | 5.326 | 5,225,577 | 59.74 | 0 | none |
| `son` | `son_genome.fna` | `AE014299.2` | Shewanella oneidensis MR-1 | 2 | 5.131 | 4,969,811 | 45.89 | 0 | contains_ambig:8 |
| `swo` | `swo_genome.fna` | `CP000448.1` | Syntrophomonas wolfei subsp. wolfei str. Goettingen G311 | 1 | 2.936 | 2,936,195 | 44.87 | 0 | none |

## Summary Ranges

- **Genomes:** 27 (all 27 matched to `Micro - organisms with KEGG Code.txt` after mapping `refr -> rfr`)
- **Total contigs:** 36 (1 to 3 per genome)
- **Genome size:** 1.523 Mb to 6.264 Mb
- **GC content:** 32.04% to 66.56%
