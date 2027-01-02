# Stage 7 — Step 7.4: Single-Metabolite Auxotrophy Matrix (`18 × 31`, `558` Dropouts)

- **Generated (UTC):** `2026-12-31T19:25:38Z` | **Protocol:** Workbook Sheet 3 (`AA = -1.0`, `Vit/Cof = -0.1`, dropout `= 0.0`, cutoff `ratio < 0.05` or `μ < 1e-4`)
- **Legend:** **`AUX`** = auxotroph (`ratio < 0.05` or `μ < 1e-4`), `PART` = partial (`0.05–0.90`), `ok` = prototroph (`≥ 0.90`), `-` = exchange absent in SBML.

| Code | Present | `μ` no-panel | `μ` full | #AUX | Auxotrophs |
|---|---:|---:|---:|---:|---|
| `dpr` | `20/31` | `0.00000` | `0.22837` | **`4`** | L-Histidine; L-Methionine; L-Tyrosine; Riboflavin (B2) |
| `gme` | `4/31` | `0.04127` | `0.06841` | **`0`** | NONE |
| `gsu` | `19/31` | `0.00000` | `0.26350` | **`1`** | Riboflavin (B2) |
| `mac` | `18/31` | `0.02691` | `0.07694` | **`0`** | NONE |
| `mba` | `17/31` | `0.00000` | `0.08504` | **`1`** | pABA (4-ABZ) |
| `mbg` | `19/31` | `0.00000` | `0.22122` | **`0`** | NONE |
| `mcj` | `13/31` | `0.00000` | `0.10741` | **`2`** | L-Histidine; L-Threonine |
| `metz` | `13/31` | `0.00000` | `0.14166` | **`2`** | L-Histidine; L-Threonine |
| `mfi` | `14/31` | `0.00000` | `0.20392` | **`2`** | L-Histidine; L-Threonine |
| `mhu` | `19/31` | `0.00000` | `0.27761` | **`2`** | L-Histidine; L-Serine |
| `mma` | `21/31` | `0.00000` | `0.22451` | **`2`** | L-Lysine; L-Proline |
| `mth` | `5/31` | `0.06216` | `0.08684` | **`0`** | NONE |
| `mthr` | `18/31` | `0.00000` | `0.27144` | **`2`** | L-Lysine; L-Proline |
| `mvc` | `19/31` | `0.00000` | `0.23174` | **`2`** | L-Lysine; L-Proline |
| `pth` | `22/31` | `0.00000` | `0.16094` | **`1`** | L-Methionine |
| `sat` | `20/31` | `0.00000` | `0.23184` | **`2`** | L-Histidine; Riboflavin (B2) |
| `sfu` | `20/31` | `0.00000` | `0.28432` | **`3`** | L-Methionine; L-Tyrosine; Riboflavin (B2) |
| `swo` | `22/31` | `0.00000` | `0.15358` | **`2`** | L-Methionine; L-Proline |

## Compact Per-Metabolite Matrix (`AUX` / `PART` / `ok` / `-`)

| Code | Alanin | Argini | Aspara | Aspart | Cystei | Glutam | Glutam | Glycin | Histid | Isoleu | Leucin | Lysine | Methio | Phenyl | Prolin | Serine | Threon | Trypto | Tyrosi | Valine | Thiami | Ribofl | Nicoti | Pantot | Pyrido | Biotin | Folate | Cobala | pABA | Lipoat | Coenzy |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `dpr` | ok | ok | ok | PART | ok | PART | PART | ok | AUX | ok | ok | ok | AUX | - | ok | ok | PART | - | AUX | ok | ok | AUX | - | - | - | - | - | - | - | - | - |
| `gme` | - | - | - | - | - | - | - | - | - | ok | ok | ok | - | - | - | - | - | - | - | ok | - | - | - | - | - | - | - | - | - | - | - |
| `gsu` | ok | ok | ok | ok | ok | PART | PART | ok | ok | ok | ok | ok | PART | - | ok | ok | PART | - | - | ok | - | AUX | - | ok | - | - | - | - | - | - | - |
| `mac` | PART | - | - | - | PART | ok | - | ok | - | ok | ok | ok | - | - | ok | - | - | ok | - | ok | ok | ok | ok | ok | - | ok | ok | ok | ok | - | - |
| `mba` | PART | - | - | - | PART | ok | - | ok | - | ok | ok | ok | - | - | ok | - | - | - | - | ok | ok | ok | ok | ok | - | ok | ok | ok | AUX | - | - |
| `mbg` | PART | ok | ok | ok | ok | PART | PART | ok | ok | - | ok | ok | - | PART | ok | ok | ok | ok | - | PART | ok | ok | - | - | - | - | - | - | - | - | - |
| `mcj` | - | - | - | PART | PART | PART | - | ok | AUX | - | ok | - | - | ok | - | PART | AUX | ok | ok | ok | - | ok | - | - | - | - | - | - | - | - | - |
| `metz` | - | ok | - | PART | ok | PART | PART | ok | AUX | - | - | - | - | ok | - | PART | AUX | ok | - | - | ok | ok | - | - | - | - | - | - | - | - | - |
| `mfi` | ok | PART | - | PART | PART | PART | - | ok | AUX | - | - | - | - | ok | ok | ok | AUX | ok | - | - | - | ok | - | - | - | - | ok | - | - | - | - |
| `mhu` | ok | ok | PART | PART | ok | PART | PART | - | AUX | ok | ok | ok | - | ok | - | AUX | ok | ok | - | ok | ok | ok | - | - | - | ok | - | - | - | - | - |
| `mma` | PART | ok | PART | PART | PART | ok | ok | ok | ok | ok | ok | AUX | - | ok | AUX | PART | ok | ok | ok | ok | ok | ok | - | - | - | - | - | - | - | - | - |
| `mth` | - | - | - | - | PART | - | - | - | - | - | - | - | - | - | ok | - | - | - | - | - | - | - | ok | - | - | ok | - | - | ok | - | - |
| `mthr` | PART | - | PART | PART | PART | ok | ok | ok | - | - | ok | AUX | - | ok | AUX | PART | - | ok | ok | ok | ok | ok | - | - | - | - | ok | - | - | - | - |
| `mvc` | PART | - | PART | PART | PART | ok | ok | ok | ok | ok | - | AUX | - | ok | AUX | ok | ok | ok | - | ok | ok | ok | - | - | - | - | ok | - | - | - | - |
| `pth` | ok | ok | PART | PART | ok | PART | PART | ok | ok | ok | ok | ok | AUX | ok | ok | ok | ok | ok | - | ok | - | ok | - | - | - | ok | ok | - | - | - | - |
| `sat` | ok | PART | ok | PART | ok | ok | ok | ok | AUX | ok | ok | ok | ok | - | ok | ok | PART | - | ok | ok | - | AUX | - | - | - | - | ok | - | - | - | - |
| `sfu` | ok | PART | ok | ok | ok | PART | PART | ok | ok | ok | ok | ok | AUX | - | ok | ok | ok | - | AUX | ok | - | AUX | - | ok | - | - | - | - | - | - | - |
| `swo` | PART | ok | ok | PART | PART | PART | PART | ok | ok | PART | ok | PART | AUX | ok | AUX | ok | ok | - | - | ok | ok | ok | - | - | - | ok | ok | - | - | - | - |
