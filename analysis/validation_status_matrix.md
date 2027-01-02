# Single Source-of-Truth Validation & Gate Status Matrix

- **Updated (UTC):** `2027-01-01T08:35:00Z`
- **Strict status policy:** A failing mandatory test (`FAIL`), skipped screen (`INCOMPLETE`), or finite-sample impossibility (`TIE_FINITE_SAMPLE`) is **never** wrapped inside an unqualified `PASS`.
- **Machine-readable TSV:** [validation_status_matrix.tsv](file:///Users/lokeshchhajer/Documents/Pipeline_using_GEMS/analysis/validation_status_matrix.tsv)

| Component | Exact Metric | Strict Status | Key Note |
|---|---|---|---|
| **Stage 00 Modules** | `11` balanced rxns, `49/49` KEGG=MetaCyc | **`PASS`** | Addendum `v1.1` added `K01604`/`K00029` |
| **Stage 01 Genomes** | `27/27` CheckM2, `26/27` FastANI | **`PASS_WITH_DOCUMENTED_GAPS`** | `metz` (`<80%` ANI) pending TYGS web |
| **Stop-check A (Stage 2)** | `M1–M5 ≥1` full carrier; `2/30` AFDB pending GPU | **`PASS_WITH_DOCUMENTED_GAPS`** | `M5`/`M6b` physiology flags required |
| **Stage 03 Step 3.2 (VFDB)** | `27/27`; `0` strict in `18` active Pool A/B | **`PASS_SCREEN_ONLY`** | Untouched per user (`dont do stage 3 changes`) |
| **Stage 03 Overall** | Only `3.2` run; `3.1, 3.3–3.8` skipped | **`INCOMPLETE`** | Do not cite Stage 3 as `PASS` |
| **Stage 04 Filter v2** | `109`-DOI, `2,659` consortia, `18` active GEMs | **`PASS`** | Depends on Stage 3 (`INCOMPLETE`) |
| **Stage 05 GEMs** | `18/18` SBML L3V1 FBCv2, `ATPM=0`, `11/11` DIET `ΔQ=0` | **`PASS`** | Remediated in Step `5.9` |
| **Stop-check B / Gate 1** | `18/18` `100%` Mbal/Cbal, MEMOTE `88.56%`, `100/109` pheno | **`PASS_WITH_DOCUMENTED_GAPS`** | `gsu` fum ferm `0.442` (`+0.061` prop) |
| **Stage 07 Baseline** | `18/18` `μ=0.014–0.106`, CFF `31→2`, `eQuilibrator` | **`PASS`** | `9` true AUX / `21` annotation gaps |
| **Stage 08 Pairs + `ΔG′`** | `99/110` SteadyCom; `10/11` old-INFEAS proven | **`PASS_WITH_DOCUMENTED_GAPS`** | `dpr+mbg` DIET feasible at `μ=0.0005` only |
| **Stage 09 Step 9.3 (v1)** | `25` floor violations (`14 < 0`) + `132` unclassified | **`SUPERSEDED_BY_STEP_9_11`** | Historical snapshot only |
| **Stage 09 Step 9.11 Bounds** | `0` negative `X`, `0` bound violations (`25/25 FEASIBLE`) | **`PASS`** | FVA split `198` frac / `48` `CH₄` flux |
| **Stage 09 Step 9.11 Solver** | Tier A: `125/132` recovered, `7 TIME_LIMIT`; LOO `3/3`; S8.6 `1/10` | **`SUPERSEDED_BY_STEP_9_12`** | Snapshot; `5/7` resolved in `9.12` |
| **Stage 09 Step 9.12 Supp.** | `5/7` TL `FEASIBLE` (`2` left: `01793, 01978`); `30` FVA rows (`02154/00615/01955`); `20/20` PyCoMo XMLs (`0` err, `582.4 MB`) | **`PARTIAL_2_TIME_LIMIT`** | `11/11` portfolio FVA & PyCoMo complete |
| **Stage 09 `T1` Strict (`K=2`)** | `0/4` top `20%` (`28/45`, `40/45`, `3/3`, `5/12`) | **`FAIL`** | Kept honestly `FAIL`; unchanged after `9.11` |
| **Stage 09 `T1c`/`T1d` (supp.)** | `T1c: 2/4 #1`; `T1d +M5: 3/3 2.01–2.91×` | **`PASS_SUPPLEMENTARY`** | Does **not** override strict `T1 FAIL` |
| **Stage 09 `T2` Nominal (`-0.05`)** | `12/14` (`mbg+mhu 0.0906`, `mfi+mhu 0.1428`) | **`FAIL_NOMINAL_TRACE`** | Strictly `L-Ser/L-Cys/Gly` trace |
| **Stage 09 `T2` Tight (`-0.005`)** | `14/14` (`3/3 INFEASIBLE`, `4/4` winners OK) | **`PASS`** | Use `AA/Vit = -0.005` in Stage 11 |
| **Stage 09 `T3` Null (`1,000×`)** | `7/8 PASS`; `DIET K=2 n=12` tied `p95` | **`TIE_FINITE_SAMPLE`** | Strict `>p95` impossible for `n ≤ 20` |
| **Stage 09 `T4` Stability** | `20`-wt `τ=0.7995`; combined `τ=0.8003` | **`PASS`** | All shifts `≥ 0.7454` (`≥ 0.60`) |
| **Stage 09 `T5` Redundancy** | `41/41` show `G` or `R` gain | **`PASS`** | TOP5 `MIET` + TOP5 `DIET` |
| **Stop-check C** | Strict `T1` `0/4 FAIL` | **`STOP_CHECK_C_FAIL_STRICT_T1`** | Never bury `T1 FAIL` inside `PASS` |
| **GATE 2 (Stage 9.9)** | `9` consortia, `31` members (`26/5/0 DROP`) | **`CONDITIONAL_HOLD_PENDING_T1_AND_SAFETY`** | Add `02154` (`CCI=0.9097`, `0` SPOF) |
| **Stage 10 DIET Structure** | `132` cands, `86` `pLDDT≥70`, `78` FS (`62/62` API OK, `562` hits, `52` HC), `3` `4/4` e-pili, `8/8` graded (`6` partial / `2` unsupported) | **`COMPLETE_CAPPED_AT_PARTIAL`** | `GS_RS11100` retried; no ColabFold → `partial` |
| **Stage 11 (v1 `11.1–11.6`)** | Circular residual `COD/C`, ignored `Ks`, `0.05` `H₂` floor, unvented CSTR | **`SUPERSEDED_BY_STAGE_11B`** | Preserved as historical snapshot |
| **Stage 11b (`11.7–11.8`)** | `57` sims, non-circular `COD ≤ 0.0273%`, `C ≤ 0.0065%`, `1.0 atm` vent, `29/29` CSV, `4/4` exec `.ipynb` (`PASS=55, TRACE_AA=2, FAIL=0`) | **`PASS_ALL_STRICT_CHECKS`** | `MIET` `Δt`-chatter `20.7%` (`1 h` vs `0.25 h`) & `6/21` FVA overlap noted |
| **Stage 11c (`11.9`)** | `19` smooth Hill (`n=4`) sims, `COD ≤ 0.0022%`, `C ≤ 0.0019%`, `R11=0.00000`; `R05`: `20.660% → 20.569%` | **`PASS_WITH_NOTES`** | Root cause: explicit LP–ODE operator splitting (`Δt ≤ 0.25 h` or QSS `pH₂`) |
| **Stage 12 Specification** | `7/7` v2 (`M5 11/11`, `61/61` pairs, `19` risks, `268` unique rows, `30` dropouts, expanded `00–12` SHA-256) | **`COMPLETE_PRELIMINARY_DESIGN_PENDING_CALIBRATION`** | All `P0–P2` audit bugs fixed; ATCC/DSMZ certs, Stage 3 (`3.1/3.3–3.8`), and bench Meas. `1–7` pending |
