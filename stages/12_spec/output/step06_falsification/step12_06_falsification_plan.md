# Stage 12 — Step 12.6: Ordered Falsification Plan — Seven Bench Measurements (v2 Remediated)

> **Designation:** Preliminary in-silico consortium design, pending experimental calibration.
> **Generated (UTC):** `2027-01-01T11:39:24Z` | **Order matters:** Run 1 → 7 in sequence.

## Pre-Bench Gate Checklist
1. Obtain official **ATCC/DSMZ sourcing & BSL-1 certificates** for the `14` active strains (`PENDING_EXTERNAL_CERT`).
2. Confirm **sulfate-free medium** for `dpr` consortia (`02154`, `01147`, `01955`).
3. Avoid poised `−0.7 V` cathodes when testing `gme` DIET (109-DOI disruption warning).
4. Optional pre-bench: upload `metz_genome.fna` to **TYGS web**, run skipped **Stage 3.1/3.3–3.8** screens before scale-up, export `PyCoMo` XML / FVA for `02154`, `00615`, `01532`, `01955`.
5. **Statistical rule for Measurement #7 (PDF p. 22):** With `n = 4` consortia, **do NOT quote a p-value** — and treat `02154 (0.9097)` vs `01536 (0.9094)` as a virtual tie (`ΔCCI = 0.0003`).

## The Seven Ordered Measurements

### Measurement 1: Donor substrate and acetate over a batch (co-culture vs donor alone)
- **Targets & Controls:** Test: Pool_A_K5_02154 (DIET), Pool_A_K5_01532 (MIET), Pool_A_K5_01536 (DIET), Pool_B_K4_00007 (55 C); Controls: solo sfu (R11), solo gme (R12), methanogen-only mbg+mhu (R13b AA-free)
- **Method:** HPLC (VFAs, ethanol, acetate) or GC; sulfate-free anoxic serum bottles | **Unit:** `mM over time (h)` | **Evidence Class:** `Model-predicted`
- **Prediction:** Solo sfu halts at pH2~20.5 kPa with Prop~10.0999 mM intact & CH4=0.000; solo gme CH4=0.000; mbg+mhu AA-free CH4~0.00005 mmol. Active co-cultures deplete substrates; Ac peaks then drops to ~0 mM via M5 (02154 pure DIET predicts Ac 5->0 mM while testing whether Prop/But require MIET co-activity).
- **Observation that refutes it:** Donor substrate consumed significantly alone without a sink, OR not consumed at all in co-culture: the syntrophy does not operate.

### Measurement 2: CH4 yield and production rate against Buswell theory
- **Targets & Controls:** Pool_A_K5_02154, Pool_A_K5_01536, Pool_A_K3_00615 (DIET); Pool_A_K5_01532, Pool_A_K5_01147 (MIET); Pool_B_K4_00007 (55 C)
- **Method:** Headspace GC (CH4, CO2) + substrate HPLC across batch (0-120 h) | **Unit:** `mol CH4 / mol substrate; mmol/L/h` | **Evidence Class:** `Model-predicted`
- **Prediction:** Near Buswell ceilings per CONSUMED substrate (propionate 1.75, butyrate 2.50, ethanol 1.50, acetate 1.00 mol CH4/mol). Stage 11b biomass-diverted %: 01532 batch 73.33% (all 4 substrates active: Prop 10->5.3172, But 5->0.6298, EtOH/Ac->0), 00007 batch 88.64%; CAVEAT: 02154 pure-DIET batch 88.11% reflects Ac (5->0 mM) + 0.11 mM Prop ONLY (But=5.0, EtOH=10.0 untouched!).
- **Observation that refutes it:** Large CH4 yield shortfall per mole of ACTUALLY consumed substrate (beyond ~10-25% biomass diversion), OR expected substrates left unconsumed: coupling is incomplete.

### Measurement 3: Relative abundance of every member over time
- **Targets & Controls:** Pool_A_K5_01536, Pool_A_K5_01532, Pool_A_K5_01147, Pool_B_K4_00007 (plus Pool_A_K5_02154 at D=0.00417 vs 0.02 h-1)
- **Method:** qPCR or 16S rRNA / mcrA amplicon sequencing at t = 0, 24, 48, 96, 120 h (and steady-state CSTR) | **Unit:** `% of community or gene copies/mL` | **Evidence Class:** `Model-predicted`
- **Prediction:** All members persist >=5% within Stage 9 0.95x mu* FVA windows (01532 MIET: gme 5.9-9.6%, mcj 5.0-40.5%, mfi 36.5-78.0%, mma 5.0-38.0%, sfu 5.0-12.1%; 01536 DIET: gme 9.8-60.6%, mcj 5.0-72.9%, mma 5.0-47.5%, mvc 5.0-72.7%, sfu 5.0-14.4%; 02154 FVA TO_BE_COMPUTED). Stage 11b predicts pure-DIET syntroph washout at D=0.02 h-1 unless HRT>=10 d (D<=0.00417 h-1).
- **Observation that refutes it:** Any designed member falls reproducibly below detection limit during steady operation: consortium collapses to fewer members.

### Measurement 4: Dissolved H2 and formate concentrations
- **Targets & Controls:** DIET candidates (02154, 01536, 00615, gme+mba) vs MIET benchmarks (01532, 01147, sfu+mhu, 00007)
- **Method:** H2 microsensor or low-level headspace GC (ppm); formate by HPLC/ion chromatography | **Unit:** `uM dissolved (and equivalent Pa via Henry's law)` | **Evidence Class:** `Model-predicted`
- **Prediction:** Thermo-box target for steady MIET: pH2 0.39-4.85 Pa, [For] <=3.99 uM (NOTE: higher 3.1-27.6 kPa peaks in Stage 11b come strictly from uncalibrated batch/low-kLa simulations, NOT the steady operating box!). DIET candidates stay near detection limit (pH2 ~1.01 Pa baseline, [For] ~0 uM; R01 unperturbed by +500 Pa H2 pulse).
- **Observation that refutes it:** Dissolved H2 or formate accumulates high enough to sustain the methanogen alone inside a DIET-labelled consortium: relabel as MIET (not DIET).

### Measurement 5: DIET specificity assay (conductive amendment, H2-incompetent acceptor, deficient donor)
- **Targets & Controls:** 02154, 01536, 00615, and gme+mba (vs MIET 01532 / sfu+mhu); candidate gme targets from Stage 10: pilin GMET_RS19160 (59 aa, 13.56% F+W+Y, pLDDT 91.62) & multiheme cyt c (CxxCH>=5: 24; hypothesis only)
- **Method:** Parallel bottles: (a) +/- biochar/magnetite/GAC (avoid poised -0.7 V cathode which disrupts gme DIET); (b) H2-incompetent acceptor (mac or mcj); (c) pilus- or cytochrome-deficient donor control (or gme-free control) | **Unit:** `CH4 rate (mmol/L/h) and lag time (h)` | **Evidence Class:** `Literature-informed hypothesis`
- **Prediction:** True DIET speeds up / shortens lag with conductive amendment, produces CH4 with H2-incompetent mac/mcj (SteadyCom gme+mcj mu*=0.09364, CH4=+1.108; gme+mac mu*=0.05199, CH4=+4.558), and fails with pilus/cytochrome-deficient donor. (Stage 10 calls capped 'partial'; mba/mcj 'unsupported' on bacterial folds — test archaeal membrane redox directly.)
- **Observation that refutes it:** No effect of conductive amendment AND failure with the H2-incompetent acceptor (or unchanged performance with deficient donor): DIET is NOT the operating route.

### Measurement 6: Leave-one-out drop-out of each redundant member (per-member predictions!)
- **Targets & Controls:** All 30 individual dropouts across 02154, 01536, 00615, 01532, 01147, 00007, 00005 (full table: step12_06_meas6_per_member_dropouts.tsv)
- **Method:** Re-inoculate consortium omitting exactly one member per bottle; quantify CH4 rate & member abundance (as Meas. #2 & #3) | **Unit:** `CH4 rate retained (%) relative to intact consortium` | **Evidence Class:** `Model-predicted`
- **Prediction:** Do NOT confuse consortium-mean R with individual dropouts! For 02154 (mean R=0.9037): -mac retains 100.0% in repaired SteadyCom (01955: 6.5891/6.5620) and 79.7% (3.64187/4.571 mmol) in Stage 11b t=6 h KO; -gme drops to 52.0% in SteadyCom (3.4098/6.5620) vs 109.6% (5.00921/4.571 mmol) in t=6 h KO. Consortium-mean R (all members): 02154=0.9037, 01536=0.8931, 01532=0.9078, 01147=0.9079, 00615=0.5284, 00007=0.6248. Sole SPOFs (gme in 01536=48.7%, mma in 00615=0.0%, mthr/pth in 00007=29.9%/20.1%) drop sharply.
- **Observation that refutes it:** A supposedly required/redundant member is removed with zero measurable change in CH4 rate, recovery, or partner abundance across stress/load: it was not needed (Gate 2 should have dropped it).

### Measurement 7: Simultaneous rank-order test of top three consortia plus MIET benchmark
- **Targets & Controls:** Single parallel run (n=4 consortia, sulfate-free, identical inoculum COD/L): (1) Pool_A_K5_02154 (DIET, CCI 0.9097, -0.05: 0.8597), (2) Pool_A_K5_01536 (DIET, CCI 0.9094, -0.05: 0.8594), (3) Pool_A_K3_00615 (DIET strict_KEEP, 0.8350), (4) Pool_A_K5_01532 (MIET benchmark, 0.8586, 0-flag/0-SPOF)
- **Method:** Parallel serum bottles/chemostats in the exact same run, measuring CH4 rate (mmol/L/h) and bulk growth rate (h-1); compare rank order vs CCI (raw & -0.05/-0.10 penalized). Do NOT quote a p-value with n=4 consortia. | **Unit:** `CH4 rate (mmol/L/h), growth (h-1), visual/rank comparison (NO p-value for n=4!)` | **Evidence Class:** `Model-predicted`
- **Prediction:** CAVEAT: 02154 (0.9097) and 01536 (0.9094) differ by only 0.0003 CCI (0.03%), far smaller than weight-shift uncertainty (tau=0.50-0.80) — treat them as a VIRTUAL TIE, not two strictly separable ranks! Testable contrasts: DIET vs MIET growth vs CH4 tradeoff (crossover <=40 e-), and raw order ({02154 ≈ 01536} > 01532 > 00615) vs -0.10/flag order (01532 > 00615 > {01536 ≈ 02154}).
- **Observation that refutes it:** Measured rank order contradicts the predicted separable contrasts (e.g., 00615 beats both 5-member DIET & MIET under raw expectations, or DIET fails to outgrow MIET): CCI is not predictive for this system. With only four consortia, do not quote a p-value.

## Per-Member Leave-One-Out Dropout Table (Measurement #6)
Full `30`-row table: [step12_06_meas6_per_member_dropouts.tsv](step12_06_meas6_per_member_dropouts.tsv).

| Consortium | Mode | Dropped | SteadyCom Retained % | Status | SPOF (post-9.11) | Stage 11b `t=6 h` KO |
|---|---|---|---:|---|---|---|
| `Pool_A_K5_01147` | MIET | `−dpr` | `77.2%` | FEASIBLE | `NO` | `NOT_RUN` |
| `Pool_A_K5_01147` | MIET | `−gme` | `78.3%` | FEASIBLE | `NO` | `NOT_RUN` |
| `Pool_A_K5_01147` | MIET | `−mfi` | `100.0%` | FEASIBLE | `NO` | `NOT_RUN` |
| `Pool_A_K5_01147` | MIET | `−mma` | `98.4%` | FEASIBLE | `NO` | `NOT_RUN` |
| `Pool_A_K5_01147` | MIET | `−mvc` | `100.0%` | FEASIBLE | `NO` | `NOT_RUN` |
| `Pool_A_K5_01532` | MIET | `−gme` | `79.0%` | FEASIBLE | `NO` | `NOT_RUN` |
| `Pool_A_K5_01532` | MIET | `−mcj` | `99.5%` | FEASIBLE | `NO` | `NOT_RUN` |
| `Pool_A_K5_01532` | MIET | `−mfi` | `100.0%` | FEASIBLE | `NO` | `NOT_RUN` |
| `Pool_A_K5_01532` | MIET | `−mma` | `99.1%` | FEASIBLE | `NO` | `NOT_RUN` |
| `Pool_A_K5_01532` | MIET | `−sfu` | `76.4%` | FEASIBLE | `NO` | `NOT_RUN` |
| `Pool_A_K5_01536` | DIET | `−gme` | `48.7%` | FEASIBLE | `YES` | `NOT_RUN` |
| `Pool_A_K5_01536` | DIET | `−mcj` | `98.5%` | FEASIBLE | `NO` | `NOT_RUN` |
| `Pool_A_K5_01536` | DIET | `−mma` | `100.0%` | FEASIBLE | `NO` | `NOT_RUN` |
| `Pool_A_K5_01536` | DIET | `−mvc` | `100.0%` | FEASIBLE | `NO` | `NOT_RUN` |
| `Pool_A_K5_01536` | DIET | `−sfu` | `99.4%` | FEASIBLE | `NO` | `NOT_RUN` |
| `Pool_A_K3_00615` | DIET | `−gme` | `58.5%` | FEASIBLE | `NO` | `NOT_RUN` |
| `Pool_A_K3_00615` | DIET | `−mma` | `0.0%` | FEASIBLE | `YES` | `NOT_RUN` |
| `Pool_A_K3_00615` | DIET | `−sfu` | `100.0%` | FEASIBLE | `NO` | `NOT_RUN` |
| `Pool_A_K5_02154` | DIET | `−dpr` | `100.0%` | FEASIBLE | `NO` | `97.5% (4.45643/4.571 mmol)` |
| `Pool_A_K5_02154` | DIET | `−gme` | `52.0%` | FEASIBLE | `NO` | `109.6% (5.00921/4.571 mmol)` |
| `Pool_A_K5_02154` | DIET | `−mac` | `100.0%` | FEASIBLE (Stage 9.11 recovered from timeout) | `NO` | `79.7% (3.64187/4.571 mmol)` |
| `Pool_A_K5_02154` | DIET | `−mma` | `100.0%` | FEASIBLE | `NO` | `107.4% (4.90886/4.571 mmol)` |
| `Pool_A_K5_02154` | DIET | `−sfu` | `99.9%` | FEASIBLE | `NO` | `95.5% (4.36577/4.571 mmol)` |
| `Pool_B_K3_00005` | MIET | `−metz` | `100.0%` | FEASIBLE | `NO` | `NOT_RUN` |
| `Pool_B_K3_00005` | MIET | `−mthr` | `29.7%` | FEASIBLE | `YES` | `NOT_RUN` |
| `Pool_B_K3_00005` | MIET | `−pth` | `19.7%` | FEASIBLE | `YES` | `NOT_RUN` |
| `Pool_B_K4_00007` | MIET | `−metz` | `100.0%` | FEASIBLE | `NO` | `NOT_RUN` |
| `Pool_B_K4_00007` | MIET | `−mth` | `100.0%` | FEASIBLE | `NO` | `NOT_RUN` |
| `Pool_B_K4_00007` | MIET | `−mthr` | `29.9%` | FEASIBLE | `YES` | `NOT_RUN` |
| `Pool_B_K4_00007` | MIET | `−pth` | `20.1%` | FEASIBLE | `YES` | `NOT_RUN` |
