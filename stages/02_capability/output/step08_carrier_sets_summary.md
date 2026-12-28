# Stage 2 — Step 2.8: Carrier Sets (`C_m`) & Stop-check A Summary

- **Generated (UTC):** `2026-12-28T12:03:55Z`
- **Strict thresholds (from `config/pipeline_config.json`, NEVER rounded up):**
  - `full` (enters `C_m`): `s == 1.00`
  - `partial` (retained & flagged, **excluded from `C_m`**): `0.67 <= s < 1.00`
  - `absent`: `s < 0.67`
- **`M6a` `2/3 = 0.6667` edge case:** `0` strains hit `2/3` (`none`). All non-full `M6a` strains scored `1/3 (0.3333)`. Strict `0.67` cutoff policy still enforced with zero rounding up.
- **KEGG strain-match caveat (`*`):** 6 genomes (`cgt*`, `dsy*`, `mba*`, `mfi*`, `mma*`, `mmp*`) are `SAME_SPECIES_DIFF_STRAIN` in KEGG `link/ko` vs. local FASTA (see Step 2.2 audit).

## Carrier Sets `C_m` and Full / Partial / Absent Counts

| Module | Name | `|R_m|` | `full` (`|C_m|`, `s=1.0`) | `C_m` (full carriers) | `partial` (`0.67<=s<1.0`, **not** in `C_m`) | `absent` (`s<0.67`) |
|---|---|---|---|---|---|---|
| `M1` | Propionate oxidation | `5` | **`5`** | `cgt*`, `dpr`, `pth`, `rfr`, `sfu` | **`3`**: `dsy*` (4/5=0.80), `gme` (4/5=0.80), `gsu` (4/5=0.80) | `19` |
| `M2` | Butyrate oxidation | `5` | **`9`** | `ckl`, `dpr`, `dsy*`, `gme`, `pae`, `pth`, `rfr`, `sfu`, `swo` | **`2`**: `ppu` (4/5=0.80), `son` (4/5=0.80) | `16` |
| `M3` | Ethanol & acetate oxidation | `5` | **`4`** | `dsy*`, `mac`, `mma*`, `mvc` | **`12`**: `cgt*` (4/5=0.80), `ckl` (4/5=0.80), `dpr` (4/5=0.80), `gme` (4/5=0.80), `gsu` (4/5=0.80), `mba*` (4/5=0.80), `mthr` (4/5=0.80), `pae` (4/5=0.80), `rfr` (4/5=0.80), `sfu` (4/5=0.80), `smar` (4/5=0.80), `son` (4/5=0.80) | `11` |
| `M4` | Hydrogenotrophic methanogenesis | `8` | **`12`** | `mac`, `mba*`, `mbg`, `mcj`, `metz`, `mfi*`, `mhu`, `mma*`, `mmp*`, `mth`, `mthr`, `mvc` | **`0`**: *(none)* | `15` |
| `M5` | Acetoclastic methanogenesis | `4` | **`11`** | `mac`, `mba*`, `mbg`, `mcj`, `mfi*`, `mhu`, `mma*`, `mmp*`, `mth`, `mthr`, `mvc` | **`1`**: `metz` (3/4=0.75) | `15` |
| `M6a` | MIET (H2 / formate transfer) | `3` | **`21`** | `dsy*`, `gme`, `gsu`, `mac`, `mba*`, `mbg`, `mcj`, `metz`, `mfi*`, `mhu`, `mma*`, `mmp*`, `mth`, `mthr`, `mvc`, `pth`, `rfr`, `sat`, `sfu`, `son`, `swo` | **`0`**: *(none)* | `6` |
| `M6b` | DIET (conductive / EET) | `4` | **`2`** | `rfr`, `smar` | **`8`**: `ckl` (3/4=0.75), `mth` (3/4=0.75), `pae` (3/4=0.75), `ppu` (3/4=0.75), `sat` (3/4=0.75), `sfu` (3/4=0.75), `son` (3/4=0.75), `swo` (3/4=0.75) | `17` |
| `M7` | Quorum sensing (AHL signalling) | `1` | **`2`** | `pae`, `smar` | **`0`**: *(none)* | `25` |

## Absent Strains by Module (`s < 0.67`)

- **`M1` (19 absent):** `ckl` (1/5=0.20), `mac` (1/5=0.20), `mba*` (1/5=0.20), `mbg` (1/5=0.20), `mcj` (0/5=0.00), `metz` (1/5=0.20), `mfi*` (2/5=0.40), `mhu` (2/5=0.40), `mma*` (1/5=0.20), `mmp*` (1/5=0.20), `mth` (1/5=0.20), `mthr` (2/5=0.40), `mvc` (1/5=0.20), `pae` (2/5=0.40), `ppu` (3/5=0.60), `sat` (2/5=0.40), `smar` (3/5=0.60), `son` (3/5=0.60), `swo` (1/5=0.20)
- **`M2` (16 absent):** `cgt*` (3/5=0.60), `gsu` (2/5=0.40), `mac` (2/5=0.40), `mba*` (2/5=0.40), `mbg` (1/5=0.20), `mcj` (1/5=0.20), `metz` (1/5=0.20), `mfi*` (1/5=0.20), `mhu` (1/5=0.20), `mma*` (2/5=0.40), `mmp*` (1/5=0.20), `mth` (1/5=0.20), `mthr` (2/5=0.40), `mvc` (2/5=0.40), `sat` (2/5=0.40), `smar` (2/5=0.40)
- **`M3` (11 absent):** `mbg` (2/5=0.40), `mcj` (2/5=0.40), `metz` (1/5=0.20), `mfi*` (2/5=0.40), `mhu` (3/5=0.60), `mmp*` (2/5=0.40), `mth` (2/5=0.40), `ppu` (2/5=0.40), `pth` (3/5=0.60), `sat` (3/5=0.60), `swo` (3/5=0.60)
- **`M4` (15 absent):** `cgt*` (0/8=0.00), `ckl` (0/8=0.00), `dpr` (1/8=0.12), `dsy*` (1/8=0.12), `gme` (1/8=0.12), `gsu` (1/8=0.12), `pae` (0/8=0.00), `ppu` (0/8=0.00), `pth` (2/8=0.25), `rfr` (0/8=0.00), `sat` (2/8=0.25), `sfu` (2/8=0.25), `smar` (0/8=0.00), `son` (0/8=0.00), `swo` (1/8=0.12)
- **`M5` (15 absent):** `cgt*` (1/4=0.25), `ckl` (1/4=0.25), `dpr` (1/4=0.25), `dsy*` (2/4=0.50), `gme` (1/4=0.25), `gsu` (1/4=0.25), `pae` (1/4=0.25), `ppu` (1/4=0.25), `pth` (1/4=0.25), `rfr` (1/4=0.25), `sat` (1/4=0.25), `sfu` (2/4=0.50), `smar` (1/4=0.25), `son` (1/4=0.25), `swo` (1/4=0.25)
- **`M6a` (6 absent):** `cgt*` (1/3=0.33), `ckl` (1/3=0.33), `dpr` (1/3=0.33), `pae` (1/3=0.33), `ppu` (1/3=0.33), `smar` (1/3=0.33)
- **`M6b` (17 absent):** `cgt*` (2/4=0.50), `dpr` (2/4=0.50), `dsy*` (2/4=0.50), `gme` (2/4=0.50), `gsu` (2/4=0.50), `mac` (2/4=0.50), `mba*` (1/4=0.25), `mbg` (0/4=0.00), `mcj` (1/4=0.25), `metz` (2/4=0.50), `mfi*` (1/4=0.25), `mhu` (2/4=0.50), `mma*` (2/4=0.50), `mmp*` (1/4=0.25), `mthr` (1/4=0.25), `mvc` (1/4=0.25), `pth` (1/4=0.25)
- **`M7` (25 absent):** `cgt*` (0/1=0.00), `ckl` (0/1=0.00), `dpr` (0/1=0.00), `dsy*` (0/1=0.00), `gme` (0/1=0.00), `gsu` (0/1=0.00), `mac` (0/1=0.00), `mba*` (0/1=0.00), `mbg` (0/1=0.00), `mcj` (0/1=0.00), `metz` (0/1=0.00), `mfi*` (0/1=0.00), `mhu` (0/1=0.00), `mma*` (0/1=0.00), `mmp*` (0/1=0.00), `mth` (0/1=0.00), `mthr` (0/1=0.00), `mvc` (0/1=0.00), `ppu` (0/1=0.00), `pth` (0/1=0.00), `rfr` (0/1=0.00), `sat` (0/1=0.00), `sfu` (0/1=0.00), `son` (0/1=0.00), `swo` (0/1=0.00)

## Stop-check A Verdict

**Status: `PASS_RAW_WITH_BIOLOGICAL_CAVEATS`**

1. **Raw genome-derived check — PASS:**
   - Modules `M1`–`M5` each have `>= 1` full carrier (`s = 1.0`) backed by real locus tags: `M1=5`, `M2=9`, `M3=4`, `M4=12`, `M5=11`.
   - Archaeal methanogens: **`12/12`** are full carriers (`8/8`) for `M4`, and **`11/12`** are full carriers (`4/4`) for `M5` (remaining: `metz` at `3/4 = 0.75`, missing `M5_02` CODH/ACS).
   - Regulatory module `M7` cleanly isolates expected Pool C quorum-sensing strains (`pae`, `smar`).
   - Zero scores were rounded up; zero hits lack locus tags.

2. **Three critical biological caveats that MUST be carried into Stage 3–4 (DO NOT ignore):**
   - **`M1` (Propionate oxidation) — RESOLVED across BOTH anaerobic Pools A & B (via Stage 0 Addendum `v1.1`):** `C_M1` now holds **both** mesophilic Pool A propionate oxidisers (**`dpr`**, **`sfu`**) **and** thermophilic Pool B (**`pth`**), plus `cgt*` (Pool C, diff-strain). Addendum `v1.1` (`stages/00_modules/output/step05_marker_sets_addendum_v1_1.md`) added KEGG-verified `OR` alternatives `EC 7.2.4.3` (`K01604`, methylmalonyl-CoA decarboxylase) to `M1_01` and `EC 1.1.1.40` (`K00029`, NADP-malic enzyme) to `M1_04`.
   - **`M5` (Acetoclastic methanogenesis) — Autotrophic false positives:** **`5` obligate hydrogenotrophs** (`mbg`, `mfi`, `mhu`, `mmp`, `mth`) score `4/4 (1.00)` on `M5` because they carry `acs` (`K01895`, `6.2.1.1`) for acetate **assimilation** plus `CODH/ACS` for autotrophic biosynthesis alongside `Mcr` and `Mtr`. Only *Methanosarcina* (`mac`, `mba*`, `mma*`, `mthr`, `mvc`) and *Methanothrix* (`mcj`) are true acetoclasts — Stage 4 must separate catabolic vs. biosynthetic `acs` using physiology/literature.
   - **`M6b` (DIET) — Generic EC rule under-scores *Geobacter*:** `gsu` = `2/4 (0.5000, absent)`, `gme` = `2/4 (0.5000, absent)` (missing `Rnf` `7.2.1.2` and `1.18.1.3`), even though Step 2.4 proved they hold **53 and 41 multiheme cytochromes (`CxxCH >= 5`, max 27 hemes)** respectively. Conversely, `rfr` and `smar` hit `4/4`. Do **not** disqualify *Geobacter* from DIET pairing in Stage 4/8/10 based on the generic `M6b` score alone.

## Diff-Strain KEGG Flagged Members Inside `C_m`

- **`M1`:** `cgt*`
- **`M2`:** `dsy*`
- **`M3`:** `dsy*`, `mma*`
- **`M4`:** `mba*`, `mfi*`, `mma*`, `mmp*`
- **`M5`:** `mba*`, `mfi*`, `mma*`, `mmp*`
- **`M6a`:** `dsy*`, `mba*`, `mfi*`, `mma*`, `mmp*`
- **`M6b`:** *(none)*
- **`M7`:** *(none)*
