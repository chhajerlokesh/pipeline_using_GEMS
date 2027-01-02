# Stage 9 — Step 9.10: Detailed Resolution of All 5 Stage 9 Critiques

- **Generated (UTC):** `2027-01-01T07:21:08Z` (prior `step01..09` preserved untouched!)

## 1. `Pool_A_K5_02155` `MIET` (`dpr,gme,mac,mvc,sfu`) — **Solver-Definitive Answer**
- **`GLPK` (`presolve=True, 30 s`) bisect `MIET`:** **`FEASIBLE`**, `μ* = 0.07390 h⁻¹`, `CH₄ = 7.4542`
- **`GLPK` (`presolve=False, 30 s`) bisect `MIET`:** **`INFEASIBLE`**, `μ* = 0.00000 h⁻¹`, `CH₄ = 0.0000`
- **`GLPK` (`presolve=True, 30 s`) bisect `DIET`:** **`FEASIBLE`**, `μ* = 0.11160 h⁻¹`, `CH₄ = 6.6893`

## 2. `T2` Condition-Matched Methanogen-Only Leak Audit
- Exact uptake reactions traced in `step10_t2_trace_and_tightened.tsv` (`AA/Vit = -0.05` vs `-0.005` vs `0.0`).
- Confirms `mbg+mhu` (`CH₄ = 0.0906`, `1.33%` of nominal `6.84`) and `mfi+mhu` (`CH₄ = 0.1428`, `2.09%`) at `AA/Vit = -0.05` (no acetate, VFA/EtOH only) come strictly from `cpd00054` (L-Ser), `cpd00084` (L-Cys), and `cpd00033` (Gly), NOT VFA/EtOH oxidation (`mba+mac` = `INFEASIBLE`, `0.0000`). At tightened `AA/Vit = -0.005` (and `0.0`), all `3/3` are `INFEASIBLE` (`CH₄ = 0.0000`), while **all 4 Stage 9 winners remain fully feasible (`μ* = 0.05388–0.11155 h⁻¹`, `CH₄ = 4.9163–6.3741`)**!

## 3. `T1` / `T1b` / `T1c` (Guild-Matched) / `T1d` (`+M5` Triads) — **Honest Status**
- **Strict original PDF `T1` rule (`K=2` flat pool):** **`0/4` `FAIL`** (kept honestly — NOT relabeled as PASS!).
- **Guild-matched `T1c` & 3-member `+M5` `T1d` (`step10_t1c_t1d_controls.tsv`):**
  - `T1c_GUILD_MATCHED` `sfu+mhu (Prop, M1xM4)`: **`1/9 (11.1%)`** (`μ*=0.02271`, `CH₄=1.5994`) → **`PASS`**
  - `T1c_GUILD_MATCHED` `sfu+mhu (Prop, M1xM4, mu*)`: **`1/9 (11.1%)`** (`μ*=0.02271`, `CH₄=1.5994`) → **`PASS`**
  - `T1c_GUILD_MATCHED` `swo+mhu (But, M2xM4)`: **`6/6 (100.0%)`** (`μ*=0.00186`, `CH₄=0.1496`) → **`MISS`**
  - `T1c_GUILD_MATCHED` `pth+mth (Prop 55C, M1xM4)`: **`2/2 (100.0%)`** (`μ*=0.00284`, `CH₄=0.1823`) → **`MISS`**
  - `T1c_GUILD_MATCHED` `gme+mba (EtOH, DIET 12 pairs, mu*)`: **`1/12 (8.3%)`** (`μ*=0.11135`, `CH₄=1.2107`) → **`PASS`**
  - `T1d_TRIAD_PLUS_M5` `sfu+mhu+mcj (Prop + M5)`: **`2.08x`** (`μ*=0.0227->0.0352`, `CH₄=1.599->3.328`) → **`PASS`**
  - `T1d_TRIAD_PLUS_M5` `swo+mhu+mcj (But + M5)`: **`2.91x`** (`μ*=0.0019->0.0019`, `CH₄=0.150->0.435`) → **`PASS`**
  - `T1d_TRIAD_PLUS_M5` `pth+mth+mthr (Prop 55C + M5)`: **`2.01x`** (`μ*=0.0028->0.0028`, `CH₄=0.182->0.366`) → **`PASS`**

## 4. `T3` Random-Null Alignment (`7/8 PASS`, 1 Finite-Sample Tie)
- `DIET K=2` has `n_pop = 12` (`1/12 = 8.3% > 5%`), so strict `top > p95` is mathematically impossible for any discrete population `n ≤ 20`. Aligned wording identically everywhere: **`7/8 PASS (1 finite-sample tie: DIET K=2, n=12, rank 1/12)`**.

## 5. Flag-Penalized `CCI_adj` Winners (Separating `strict KEEP` from Robustness!)
- **`Pool A DIET` (`-0.05`/flag):** **`Pool_A_K5_01536` (`gme,mcj,mma,mvc,sfu`)** `CCI_adj = 0.8594` (`strict_KEEP=NO`, `R=0.8931`, `S=0.9750`, `SPOF=gme`)
- **`Pool A DIET` (`-0.10`/flag):** **`Pool_A_K3_00615` (`gme,mma,sfu`)** `CCI_adj = 0.8350` (`strict_KEEP=YES`, `R=0.5284`, `S=0.9800`, `SPOF=mma`)
- **`Pool A MIET` (`-0.05`/flag):** **`Pool_A_K5_01532` (`gme,mcj,mfi,mma,sfu`)** `CCI_adj = 0.8586` (`strict_KEEP=YES`, `R=0.9078`, `S=0.9350`, `SPOF=none`)
