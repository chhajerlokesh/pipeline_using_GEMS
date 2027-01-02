# Stage 9 — Step 9.10: Risk-Adjusted `CCI_adj` Sensitivity Matrix (`core51`)

- **Generated (UTC):** `2027-01-01T07:21:08Z` — penalizes each flagged strain (`dpr`, `mvc`, `metz`, `sat`) by `0.00`, `-0.05`, or `-0.10` per member.
- **Takeaway:** Shows transparently **which winners survive** risk penalization AND why `strict_KEEP` alone ≠ robustness (`R`/`S`/`SPOF` shown side-by-side!).

## Top 5 `Pool A DIET` at Penalty `0.00` vs `-0.05` vs `-0.10`
| ID | Members | `strict_KEEP` | Flags | `S` | `R` | `SPOF` | `CCI (0.00)` | `CCI (-0.05)` | `CCI (-0.10)` |
|---|---|---|---|---:|---:|---|---:|---:|---:|
| `Pool_A_K5_01536` | `gme,mcj,mma,mvc,sfu` | `NO` | `1` | `0.9750` | `0.8931` | `gme` | `0.9094` | **`0.8594`** | `0.8094` |
| `Pool_A_K5_01505` | `gme,mac,mma,mvc,sfu` | `NO` | `1` | `0.9500` | `0.8807` | `gme` | `0.9009` | **`0.8509`** | `0.8009` |
| `Pool_A_K4_00896` | `gme,mma,mvc,sfu` | `NO` | `1` | `0.9400` | `0.8477` | `gme` | `0.8924` | **`0.8424`** | `0.7924` |
| `Pool_A_K3_00615` | `gme,mma,sfu` | `YES` | `0` | `0.9800` | `0.5284` | `mma` | `0.8350` | **`0.8350`** | `0.8350` |
| `Pool_A_K5_02154` | `dpr,gme,mac,mma,sfu` | `NO` | `1` | `0.9800` | `0.7037` | `mac` | `0.8697` | **`0.8197`** | `0.7697` |
| `Pool_A_K5_02169` | `dpr,gme,mcj,mma,sfu` | `NO` | `1` | `0.9850` | `0.6298` | `gme,mcj` | `0.8572` | **`0.8072`** | `0.7572` |
| `Pool_A_K5_02155` | `dpr,gme,mac,mvc,sfu` | `NO` | `2` | `0.9800` | `0.8746` | `gme` | `0.9052` | **`0.8052`** | `0.7052` |
| `Pool_A_K5_01144` | `dpr,gme,mcj,mma,mvc` | `NO` | `2` | `0.9600` | `0.8421` | `gme` | `0.8963` | **`0.7963`** | `0.6963` |

## Top 5 `Pool A MIET` at Penalty `-0.05`
| ID | Members | `strict_KEEP` | Flags | `S` | `R` | `SPOF` | `CCI (0.00)` | `CCI (-0.05)` | `CCI (-0.10)` |
|---|---|---|---|---:|---:|---|---:|---:|---:|
| `Pool_A_K5_01532` | `gme,mcj,mfi,mma,sfu` | `YES` | `0` | `0.9350` | `0.9078` | `none` | `0.8586` | **`0.8586`** | `0.8586` |
| `Pool_A_K4_00892` | `gme,mfi,mma,sfu` | `YES` | `0` | `0.9350` | `0.8868` | `none` | `0.8563` | **`0.8563`** | `0.8563` |
| `Pool_A_K5_01539` | `gme,mfi,mma,mvc,sfu` | `NO` | `1` | `0.9200` | `0.9097` | `none` | `0.8632` | **`0.8132`** | `0.7632` |
| `Pool_A_K5_01109` | `dpr,gme,mac,mfi,mma` | `NO` | `1` | `0.9400` | `0.9129` | `none` | `0.8631` | **`0.8131`** | `0.7631` |
| `Pool_A_K5_01502` | `gme,mac,mfi,mvc,sfu` | `NO` | `1` | `0.9400` | `0.9157` | `none` | `0.8609` | **`0.8109`** | `0.7609` |
| `Pool_A_K5_01533` | `gme,mcj,mfi,mvc,sfu` | `NO` | `1` | `0.9350` | `0.9052` | `none` | `0.8584` | **`0.8084`** | `0.7584` |
| `Pool_A_K4_00893` | `gme,mfi,mvc,sfu` | `NO` | `1` | `0.9350` | `0.8933` | `none` | `0.8570` | **`0.8070`** | `0.7570` |
| `Pool_A_K5_02172` | `dpr,gme,mfi,mma,sfu` | `NO` | `1` | `0.9400` | `0.8237` | `mma` | `0.8439` | **`0.7939`** | `0.7439` |
