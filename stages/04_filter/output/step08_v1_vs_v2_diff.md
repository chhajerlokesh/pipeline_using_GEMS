# Stage 4 Diff Report: `v1` (pre-109-DOI) → `v2` (109-DOI + Step 3.2 VFDB)

- **Generated (UTC):** `2026-12-31T07:37:07Z`
- **v1 snapshot preserved:** `stages/04_filter/output/v1_pre_109doi/`

## Summary Count Shift

| Metric | Stage 4 v1 | Stage 4 v2 | Delta |
|---|---:|---:|---:|
| Active `Pool_A` strains | `17` (`8 ox × 9 meth`) | **`14` (`6 ox × 8 meth`)** | `-3` (`-2 ox, -1 meth`) |
| Active `Pool_B` strains | `4` (`1 ox × 3 meth`) | **`4` (`1 ox × 3 meth`)** | `0` |
| Total active GEMs (Stage 5) | `21` (`9 Bact + 12 Arch`) | **`18` (`7 Bact + 11 Arch`)** | `-3` |
| `Pool_C` (negative controls) | `4` | **`5`** (`+ son`) | `+1` |
| Excluded | `2` (`rfr, son`) | **`4`** (`ckl, dsy, mmp, rfr`) | `+2` |
| Frozen `Pool_A` consortia | `7,164` | **`2,652`** *(strict KEEP-only: `742`)* | `-4,512` |
| Frozen `Pool_B` consortia | `7` | **`7`** | `0` |
| **Total frozen consortia** | **`7,171`** | **`2,659`** | **`-4,512`** |
| `mmp + mcj` salinity clash | `344` | **`0`** | `-344` |
| Kinetic DOIs cited | summary notes | **`109` unique DOIs (`0` missing)** | `+109` |
| Step 3.2 `VFDB` screen | `SKIPPED` | **`DONE` (`0` toxins/T3SS in `18/18` A+B)** | resolved |

## Strain-Level Reclassifications (`v1 → v2`)

| Code | v1 Pool | v2 Pool | Reason (109-DOI / VFDB) |
|---|---|---|---|
| `ckl` | `Pool_A` | **`EXCLUDED_CHAIN_ELONGATOR`** | VETO (Misclassified Chain Elongator) |
| `dsy` | `Pool_A` | **`EXCLUDED_OFF_TARGET`** | EXCLUDE (Off-Target Dechlorinator) |
| `mmp` | `Pool_A` | **`EXCLUDED_MARINE_SALINITY`** | EXCLUDE (Marine Salinity) |
| `rfr` | `EXCLUDED_TEMP_FAIL` | **`EXCLUDED_TEMP_AND_NO_DIET`** | EXCLUDE (No AD DIET Evidence) |
| `son` | `EXCLUDED_SUBSTRATE` | **`Pool_C`** | VETO / NEGATIVE CONTROL |
