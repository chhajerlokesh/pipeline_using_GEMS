# Stage 1 — Step 1.4: Taxonomy & Domain Placement (NCBI + GTDB REST API)

- **GTDB API metadata:** `unknown`
- **Cache:** `stages/01_genomes/raw-data/gtdb_ncbi_cache/` (100% offline replayable)
- **Provenance note:** Accession-based lookup against NCBI E-utilities + GTDB REST API (avoids ~100+ GB local GTDB-Tk DB). Local FASTA size/GC% checked against GTDB deposits AND paired with Step 1.5 FastANI. Full sequence-based `gtdbtk classify_wf` on Galaxy/KBase remains an optional confirmation.

| Code | Assembly | Domain | GTDB species | Type status (GTDB / NCBI) | Local vs GTDB bp | Local vs GTDB CheckM2 (comp/cont %) |
|---|---|---|---|---|---|---|
| `cgt` | `GCF_000011325.1` | `d__Bacteria` | `s__Corynebacterium glutamicum` | type strain of species / type | 3,309,401 vs 3309401 | 100.00/0.25 vs 100.00/0.29 |
| `ckl` | `GCF_000016505.1` | `d__Bacteria` | `s__Clostridium_B kluyveri` | type strain of species / type | 4,023,800 vs 4023800 | 100.00/0.66 vs 99.99/0.60 |
| `dpr` | `GCF_000186885.1` | `d__Bacteria` | `s__Desulfobulbus propionicus` | type strain of species / type | 3,851,869 vs 3851869 | 99.94/0.43 vs 99.88/0.45 |
| `dsy` | `GCF_000021925.1` | `d__Bacteria` | `s__Desulfitobacterium hafniense` | type strain of species / type | 5,279,134 vs 5279134 | 100.00/1.19 vs 100.00/1.05 |
| `gme` | `GCF_000012925.1` | `d__Bacteria` | `s__Geobacter metallireducens` | type strain of species / type | 4,011,182 vs 4011182 | 100.00/0.56 vs 100.00/0.54 |
| `gsu` | `GCF_000007985.2` | `d__Bacteria` | `s__Geobacter sulfurreducens` | type strain of species / type | 3,814,128 vs 3814128 | 99.91/0.32 vs 99.91/0.27 |
| `mac` | `GCF_000007345.1` | `d__Archaea` | `s__Methanosarcina acetivorans` | type strain of species / type | 5,751,492 vs 5751492 | 99.96/1.44 vs 99.98/1.23 |
| `mba` | `GCF_000970025.1` | `d__Archaea` | `s__Methanosarcina barkeri` | type strain of species / type | 4,574,907 vs 4574907 | 99.88/0.94 vs 99.88/0.94 |
| `mbg` | `GCF_000304355.2` | `d__Archaea` | `s__Methanoculleus bourgensis` | type strain of species / type | 2,789,774 vs 2789774 | 99.91/0.54 vs 99.95/0.55 |
| `mcj` | `GCF_000204415.1` | `d__Archaea` | `s__Methanothrix soehngenii` | type strain of heterotypic synonym / type | 3,026,645 vs 3026645 | 99.97/1.21 vs 99.96/1.21 |
| `metz` | `GCA_003584625.1` | `d__Archaea` | `s__Methanothermobacter_A sp003584625` | not type material / - | 1,522,738 vs 1522738 | 99.95/0.00 vs 99.96/0.00 |
| `mfi` | `GCF_001458655.1` | `d__Archaea` | `s__Methanobacterium formicicum` | not type material / - | 2,494,510 vs 2494510 | 99.95/0.50 vs 99.97/0.46 |
| `mhu` | `GCF_000013445.1` | `d__Archaea` | `s__Methanospirillum hungatei` | type strain of species / type | 3,544,738 vs 3544738 | 99.96/1.88 vs 99.97/1.57 |
| `mma` | `GCF_000970205.1` | `d__Archaea` | `s__Methanosarcina mazei` | type strain of species / type | 4,142,816 vs 4142816 | 99.97/2.17 vs 99.97/2.02 |
| `mmp` | `GCF_002945325.1` | `d__Archaea` | `s__Methanococcus maripaludis` | type strain of species / type | 1,714,918 vs 1714918 | 99.72/0.21 vs 99.46/0.23 |
| `mth` | `GCF_027554905.1` | `d__Archaea` | `s__Methanothermobacter thermautotrophicus` | type strain of species / type | 1,751,429 vs 1751429 | 99.99/0.04 vs 99.99/0.03 |
| `mthr` | `GCF_000969885.1` | `d__Archaea` | `s__Methanosarcina thermophila` | type strain of species / type | 3,127,379 vs 3127379 | 99.95/0.81 vs 99.95/0.78 |
| `mvc` | `GCF_000969905.1` | `d__Archaea` | `s__Methanosarcina vacuolata` | type strain of species / type | 4,563,885 vs 4563885 | 99.98/0.79 vs 99.99/0.86 |
| `pae` | `GCF_000006765.1` | `d__Bacteria` | `s__Pseudomonas aeruginosa` | not type material / - | 6,264,404 vs 6264404 | 100.00/0.12 vs 100.00/0.12 |
| `ppu` | `GCF_042159195.1` | `d__Bacteria` | `s__Aquipseudomonas alloputida` | not type material / - | 6,185,132 vs 6185132 | 100.00/0.12 vs 100.00/0.12 |
| `pth` | `GCF_000010565.1` | `d__Bacteria` | `s__Pelotomaculum thermopropionicum` | type strain of species / - | 3,025,375 vs 3025375 | 100.00/1.24 vs 99.99/1.29 |
| `rfr` | `GCF_000013605.1` | `d__Bacteria` | `s__Rhodoferax ferrireducens` | type strain of species / type | 4,969,784 vs 4969784 | 100.00/0.16 vs 100.00/0.14 |
| `sat` | `GCF_000013405.1` | `d__Bacteria` | `s__Syntrophus aciditrophicus` | type strain of species / type | 3,179,300 vs 3179300 | 100.00/2.62 vs 100.00/2.67 |
| `sfu` | `GCF_000014965.1` | `d__Bacteria` | `s__Syntrophobacter fumaroxidans` | type strain of species / type | 4,990,251 vs 4990251 | 99.15/4.99 vs 99.15/4.92 |
| `smar` | `GCF_000828775.1` | `d__Bacteria` | `s__Serratia sarumanii` | not type material / - | 5,326,023 vs 5326023 | 100.00/0.91 vs 100.00/0.87 |
| `son` | `GCF_000146165.2` | `d__Bacteria` | `s__Shewanella oneidensis` | type strain of species / type | 5,131,424 vs 5131424 | 100.00/0.45 vs 100.00/0.44 |
| `swo` | `GCF_000014725.1` | `d__Bacteria` | `s__Syntrophomonas wolfei` | not type material / type | 2,936,195 vs 2936195 | 99.02/0.29 vs 98.69/0.23 |
