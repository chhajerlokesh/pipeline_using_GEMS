#!/usr/bin/env python3
"""Stage 12 Step 12.6 — Remediated v2: Ordered Falsification Plan (7 Bench Measurements)
+ exact per-member dropout table (step12_06_meas6_per_member_dropouts.tsv).

Fixes:
  - P0 #2: Stops conflating consortium-mean R=0.9037 with single-member -mac retention!
           Emits all 30 individual LOO dropout predictions (repaired Stage 9.11 -mac = 100.0%
           [6.5891 vs 6.5620] vs mean R=0.9037 vs Stage 11b t=6h KO -mac = 79.7%).
  - P1 #9: Clarifies Meas. #2 (02154 88.11% Buswell = Ac + 0.11 mM Prop only), Meas. #4 (steady
           0.39-4.85 Pa box vs uncalibrated batch/low-kLa spikes 3.1-27.6 kPa), and Meas. #7
           (02154 0.9097 vs 01536 0.9094 = 0.0003 tie < weight uncertainty; NO p-value for n=4!).
"""
import csv
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "stages/12_spec/output/step06_falsification"
AUDIT_PATH = ROOT / "stages/12_spec/analysis/step06_falsification_audit.txt"

MEAS6_CONSORTIA = [
    ("Pool_A_K5_02154", "DIET"),
    ("Pool_A_K5_01536", "DIET"),
    ("Pool_A_K3_00615", "DIET"),
    ("Pool_A_K5_01532", "MIET"),
    ("Pool_A_K5_01147", "MIET"),
    ("Pool_B_K4_00007", "MIET"),
    ("Pool_B_K3_00005", "MIET"),
]


def read_tsv(path: Path):
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, fieldnames, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    AUDIT_PATH.parent.mkdir(parents=True, exist_ok=True)

    s11 = {r["run_id"]: r for r in read_tsv(ROOT / "stages/11_dynamics/output/step07_remediated/step07_all_simulations_summary.tsv")}
    loo_fix = {r["consortium_id"]: r for r in read_tsv(ROOT / "stages/09_gate2/output/step11_repaired/step11_loo_corrected_cci.tsv")}
    cci_pen = {(r["consortium_id"], r["mode"]): r for r in read_tsv(ROOT / "stages/09_gate2/output/step10_resolved/step10_cci_flag_penalty_matrix.tsv")}
    s10 = {r["strain_code"]: r for r in read_tsv(ROOT / "stages/10_diet_structure/output/step05_competence/step10_05_diet_competence_calls.tsv")}
    pilins = read_tsv(ROOT / "stages/10_diet_structure/output/step04_metrics/step10_04_pilin_metrics.tsv")
    gme_epili = [r for r in pilins if r.get("strain_code") == "gme" and str(r.get("meets_4of4", r.get("epili_4of4", ""))).upper() in ("YES", "TRUE", "1")]
    gme_pilin_id = gme_epili[0].get("locus_tag", "GMET_RS19160") if gme_epili else "GMET_RS19160"

    # Build exact per-member dropout table with Stage 9.11 LOO recovery & Stage 11b t=6h KO!
    loo_raw = read_tsv(ROOT / "stages/09_gate2/output/step05_loo/step05_loo_members_detail.tsv")
    loo_rec = {(r["id"], r["mode"]): r for r in read_tsv(ROOT / "stages/09_gate2/output/step11_repaired/step11_timeout_vs_infeasible_audit.tsv") if r["source"] == "STAGE9_LOO"}
    s11_ko_map = {
        ("Pool_A_K5_02154", "dpr"): "SCEN_02154_minus_dpr_6h",
        ("Pool_A_K5_02154", "gme"): "SCEN_02154_minus_gme_6h",
        ("Pool_A_K5_02154", "mac"): "SCEN_02154_minus_mac_6h",
        ("Pool_A_K5_02154", "mma"): "SCEN_02154_minus_mma_6h",
        ("Pool_A_K5_02154", "sfu"): "SCEN_02154_minus_sfu_6h",
    }
    ch4_02154_b = float(s11["R01_DIET_02154_batch"]["CH4_total_mmol"])

    target_set = set(MEAS6_CONSORTIA)
    drop_rows = []
    for r in loo_raw:
        key = (r["consortium_id"], r["mode"])
        if key not in target_set:
            continue
        rem = r["removed_member"]
        ch4_0 = float(r["ch4_intact"])
        rec_key = (f"{r['consortium_id']}__minus_{rem}", r["mode"])
        if rec_key in loo_rec:
            rr = loo_rec[rec_key]
            ch4_m = float(rr["new_CH4"])
            ret_pct = min(100.0, (ch4_m / ch4_0) * 100.0)
            st = f"FEASIBLE (Stage 9.11 recovered from timeout)"
            spof = "NO"
            src = "Stage 9.11 LOO recovery"
        else:
            ch4_m = float(r["ch4_minus_i"])
            ret_pct = float(r["ch4_retention_i"]) * 100.0
            st = r["status_remaining"]
            spof = r["is_single_point_of_failure"]
            src = "Stage 9.5 LOO"

        ko_id = s11_ko_map.get((r["consortium_id"], rem))
        if ko_id and ko_id in s11:
            s11_pct = f"{(float(s11[ko_id]['CH4_total_mmol']) / ch4_02154_b) * 100.0:.1f}% ({s11[ko_id]['CH4_total_mmol']}/{ch4_02154_b:.3f} mmol)"
        else:
            s11_pct = "NOT_RUN"

        drop_rows.append({
            "consortium_id": r["consortium_id"], "mode": r["mode"],
            "dropped_member": rem, "members_remaining": r["members_remaining"],
            "steadycom_status": st,
            "ch4_intact_mmol_gDW_h": f"{ch4_0:.4f}",
            "ch4_minus_i_mmol_gDW_h": f"{ch4_m:.4f}",
            "steadycom_CH4_retained_pct": f"{ret_pct:.1f}%",
            "lost_modules_raw_stage95": r["lost_modules"],
            "is_SPOF_post911": spof,
            "stage11b_t6h_KO_retained": s11_pct,
            "source": src,
            "evidence_class": "Model-predicted",
        })
    write_tsv(OUT_DIR / "step12_06_meas6_per_member_dropouts.tsv", list(drop_rows[0].keys()), drop_rows)

    r_02154 = loo_fix["Pool_A_K5_02154"]["new_R"]
    r_01536 = cci_pen[("Pool_A_K5_01536", "DIET")]["R"]
    r_01532 = cci_pen[("Pool_A_K5_01532", "MIET")]["R"]
    r_00615 = cci_pen[("Pool_A_K3_00615", "DIET")]["R"]
    r_01147 = cci_pen[("Pool_A_K5_01147", "MIET")]["R"]
    r_00007 = cci_pen[("Pool_B_K4_00007", "MIET")]["R"]
    mac_row = next(x for x in drop_rows if x["consortium_id"] == "Pool_A_K5_02154" and x["dropped_member"] == "mac")
    gme_row = next(x for x in drop_rows if x["consortium_id"] == "Pool_A_K5_02154" and x["dropped_member"] == "gme")

    rows = [
        {
            "order": "1",
            "measurement": "Donor substrate and acetate over a batch (co-culture vs donor alone)",
            "target_consortia_and_controls": "Test: Pool_A_K5_02154 (DIET), Pool_A_K5_01532 (MIET), Pool_A_K5_01536 (DIET), Pool_B_K4_00007 (55 C); Controls: solo sfu (R11), solo gme (R12), methanogen-only mbg+mhu (R13b AA-free)",
            "method": "HPLC (VFAs, ethanol, acetate) or GC; sulfate-free anoxic serum bottles",
            "unit": "mM over time (h)",
            "quantitative_prediction": f"Solo sfu halts at pH2~20.5 kPa with Prop~{s11['R11_CTRL_DONOR_SFU_batch']['S_prop_final_mM']} mM intact & CH4=0.000; solo gme CH4=0.000; mbg+mhu AA-free CH4~{s11['R13b_CTRL_METH_AA0_batch']['CH4_total_mmol']} mmol. Active co-cultures deplete substrates; Ac peaks then drops to ~0 mM via M5 (02154 pure DIET predicts Ac 5->0 mM while testing whether Prop/But require MIET co-activity).",
            "refuting_observation": "Donor substrate consumed significantly alone without a sink, OR not consumed at all in co-culture: the syntrophy does not operate.",
            "evidence_class": "Model-predicted",
        },
        {
            "order": "2",
            "measurement": "CH4 yield and production rate against Buswell theory",
            "target_consortia_and_controls": "Pool_A_K5_02154, Pool_A_K5_01536, Pool_A_K3_00615 (DIET); Pool_A_K5_01532, Pool_A_K5_01147 (MIET); Pool_B_K4_00007 (55 C)",
            "method": "Headspace GC (CH4, CO2) + substrate HPLC across batch (0-120 h)",
            "unit": "mol CH4 / mol substrate; mmol/L/h",
            "quantitative_prediction": f"Near Buswell ceilings per CONSUMED substrate (propionate 1.75, butyrate 2.50, ethanol 1.50, acetate 1.00 mol CH4/mol). Stage 11b biomass-diverted %: 01532 batch {s11['R05_MIET_01532_batch']['buswell_pct_uncapped']}% (all 4 substrates active: Prop 10->{s11['R05_MIET_01532_batch']['S_prop_final_mM']}, But 5->{s11['R05_MIET_01532_batch']['S_but_final_mM']}, EtOH/Ac->0), 00007 batch {s11['R04_POOLB_00007_batch']['buswell_pct_uncapped']}%; CAVEAT: 02154 pure-DIET batch {s11['R01_DIET_02154_batch']['buswell_pct_uncapped']}% reflects Ac (5->0 mM) + 0.11 mM Prop ONLY (But=5.0, EtOH=10.0 untouched!).",
            "refuting_observation": "Large CH4 yield shortfall per mole of ACTUALLY consumed substrate (beyond ~10-25% biomass diversion), OR expected substrates left unconsumed: coupling is incomplete.",
            "evidence_class": "Model-predicted",
        },
        {
            "order": "3",
            "measurement": "Relative abundance of every member over time",
            "target_consortia_and_controls": "Pool_A_K5_01536, Pool_A_K5_01532, Pool_A_K5_01147, Pool_B_K4_00007 (plus Pool_A_K5_02154 at D=0.00417 vs 0.02 h-1)",
            "method": "qPCR or 16S rRNA / mcrA amplicon sequencing at t = 0, 24, 48, 96, 120 h (and steady-state CSTR)",
            "unit": "% of community or gene copies/mL",
            "quantitative_prediction": "All members persist >=5% within Stage 9 0.95x mu* FVA windows (01532 MIET: gme 5.9-9.6%, mcj 5.0-40.5%, mfi 36.5-78.0%, mma 5.0-38.0%, sfu 5.0-12.1%; 01536 DIET: gme 9.8-60.6%, mcj 5.0-72.9%, mma 5.0-47.5%, mvc 5.0-72.7%, sfu 5.0-14.4%; 02154 FVA TO_BE_COMPUTED). Stage 11b predicts pure-DIET syntroph washout at D=0.02 h-1 unless HRT>=10 d (D<=0.00417 h-1).",
            "refuting_observation": "Any designed member falls reproducibly below detection limit during steady operation: consortium collapses to fewer members.",
            "evidence_class": "Model-predicted",
        },
        {
            "order": "4",
            "measurement": "Dissolved H2 and formate concentrations",
            "target_consortia_and_controls": "DIET candidates (02154, 01536, 00615, gme+mba) vs MIET benchmarks (01532, 01147, sfu+mhu, 00007)",
            "method": "H2 microsensor or low-level headspace GC (ppm); formate by HPLC/ion chromatography",
            "unit": "uM dissolved (and equivalent Pa via Henry's law)",
            "quantitative_prediction": "Thermo-box target for steady MIET: pH2 0.39-4.85 Pa, [For] <=3.99 uM (NOTE: higher 3.1-27.6 kPa peaks in Stage 11b come strictly from uncalibrated batch/low-kLa simulations, NOT the steady operating box!). DIET candidates stay near detection limit (pH2 ~1.01 Pa baseline, [For] ~0 uM; R01 unperturbed by +500 Pa H2 pulse).",
            "refuting_observation": "Dissolved H2 or formate accumulates high enough to sustain the methanogen alone inside a DIET-labelled consortium: relabel as MIET (not DIET).",
            "evidence_class": "Model-predicted",
        },
        {
            "order": "5",
            "measurement": "DIET specificity assay (conductive amendment, H2-incompetent acceptor, deficient donor)",
            "target_consortia_and_controls": f"02154, 01536, 00615, and gme+mba (vs MIET 01532 / sfu+mhu); candidate gme targets from Stage 10: pilin {gme_pilin_id} (59 aa, 13.56% F+W+Y, pLDDT 91.62) & multiheme cyt c (CxxCH>=5: {s10['gme']['n_cxxch_ge5']}; hypothesis only)",
            "method": "Parallel bottles: (a) +/- biochar/magnetite/GAC (avoid poised -0.7 V cathode which disrupts gme DIET); (b) H2-incompetent acceptor (mac or mcj); (c) pilus- or cytochrome-deficient donor control (or gme-free control)",
            "unit": "CH4 rate (mmol/L/h) and lag time (h)",
            "quantitative_prediction": "True DIET speeds up / shortens lag with conductive amendment, produces CH4 with H2-incompetent mac/mcj (SteadyCom gme+mcj mu*=0.09364, CH4=+1.108; gme+mac mu*=0.05199, CH4=+4.558), and fails with pilus/cytochrome-deficient donor. (Stage 10 calls capped 'partial'; mba/mcj 'unsupported' on bacterial folds — test archaeal membrane redox directly.)",
            "refuting_observation": "No effect of conductive amendment AND failure with the H2-incompetent acceptor (or unchanged performance with deficient donor): DIET is NOT the operating route.",
            "evidence_class": "Literature-informed hypothesis",
        },
        {
            "order": "6",
            "measurement": "Leave-one-out drop-out of each redundant member (per-member predictions!)",
            "target_consortia_and_controls": "All 30 individual dropouts across 02154, 01536, 00615, 01532, 01147, 00007, 00005 (full table: step12_06_meas6_per_member_dropouts.tsv)",
            "method": "Re-inoculate consortium omitting exactly one member per bottle; quantify CH4 rate & member abundance (as Meas. #2 & #3)",
            "unit": "CH4 rate retained (%) relative to intact consortium",
            "quantitative_prediction": f"Do NOT confuse consortium-mean R with individual dropouts! For 02154 (mean R={r_02154}): -mac retains {mac_row['steadycom_CH4_retained_pct']} in repaired SteadyCom (01955: 6.5891/6.5620) and {mac_row['stage11b_t6h_KO_retained']} in Stage 11b t=6 h KO; -gme drops to {gme_row['steadycom_CH4_retained_pct']} in SteadyCom (3.4098/6.5620) vs {gme_row['stage11b_t6h_KO_retained']} in t=6 h KO. Consortium-mean R (all members): 02154={r_02154}, 01536={r_01536}, 01532={r_01532}, 01147={r_01147}, 00615={r_00615}, 00007={r_00007}. Sole SPOFs (gme in 01536=48.7%, mma in 00615=0.0%, mthr/pth in 00007=29.9%/20.1%) drop sharply.",
            "refuting_observation": "A supposedly required/redundant member is removed with zero measurable change in CH4 rate, recovery, or partner abundance across stress/load: it was not needed (Gate 2 should have dropped it).",
            "evidence_class": "Model-predicted",
        },
        {
            "order": "7",
            "measurement": "Simultaneous rank-order test of top three consortia plus MIET benchmark",
            "target_consortia_and_controls": "Single parallel run (n=4 consortia, sulfate-free, identical inoculum COD/L): (1) Pool_A_K5_02154 (DIET, CCI 0.9097, -0.05: 0.8597), (2) Pool_A_K5_01536 (DIET, CCI 0.9094, -0.05: 0.8594), (3) Pool_A_K3_00615 (DIET strict_KEEP, 0.8350), (4) Pool_A_K5_01532 (MIET benchmark, 0.8586, 0-flag/0-SPOF)",
            "method": "Parallel serum bottles/chemostats in the exact same run, measuring CH4 rate (mmol/L/h) and bulk growth rate (h-1); compare rank order vs CCI (raw & -0.05/-0.10 penalized). Do NOT quote a p-value with n=4 consortia.",
            "unit": "CH4 rate (mmol/L/h), growth (h-1), visual/rank comparison (NO p-value for n=4!)",
            "quantitative_prediction": "CAVEAT: 02154 (0.9097) and 01536 (0.9094) differ by only 0.0003 CCI (0.03%), far smaller than weight-shift uncertainty (tau=0.50-0.80) — treat them as a VIRTUAL TIE, not two strictly separable ranks! Testable contrasts: DIET vs MIET growth vs CH4 tradeoff (crossover <=40 e-), and raw order ({02154 ≈ 01536} > 01532 > 00615) vs -0.10/flag order (01532 > 00615 > {01536 ≈ 02154}).",
            "refuting_observation": "Measured rank order contradicts the predicted separable contrasts (e.g., 00615 beats both 5-member DIET & MIET under raw expectations, or DIET fails to outgrow MIET): CCI is not predictive for this system. With only four consortia, do not quote a p-value.",
            "evidence_class": "Model-predicted",
        },
    ]

    write_tsv(OUT_DIR / "step12_06_seven_bench_measurements.tsv", list(rows[0].keys()), rows)

    lines = [
        "# Stage 12 — Step 12.6: Ordered Falsification Plan — Seven Bench Measurements (v2 Remediated)",
        "",
        "> **Designation:** Preliminary in-silico consortium design, pending experimental calibration.",
        f"> **Generated (UTC):** `{datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}` | **Order matters:** Run 1 → 7 in sequence.",
        "",
        "## Pre-Bench Gate Checklist",
        "1. Obtain official **ATCC/DSMZ sourcing & BSL-1 certificates** for the `14` active strains (`PENDING_EXTERNAL_CERT`).",
        "2. Confirm **sulfate-free medium** for `dpr` consortia (`02154`, `01147`, `01955`).",
        "3. Avoid poised `−0.7 V` cathodes when testing `gme` DIET (109-DOI disruption warning).",
        "4. Optional pre-bench: upload `metz_genome.fna` to **TYGS web**, run skipped **Stage 3.1/3.3–3.8** screens before scale-up, export `PyCoMo` XML / FVA for `02154`, `00615`, `01532`, `01955`.",
        "5. **Statistical rule for Measurement #7 (PDF p. 22):** With `n = 4` consortia, **do NOT quote a p-value** — and treat `02154 (0.9097)` vs `01536 (0.9094)` as a virtual tie (`ΔCCI = 0.0003`).",
        "",
        "## The Seven Ordered Measurements",
        "",
    ]
    for r in rows:
        lines += [
            f"### Measurement {r['order']}: {r['measurement']}",
            f"- **Targets & Controls:** {r['target_consortia_and_controls']}",
            f"- **Method:** {r['method']} | **Unit:** `{r['unit']}` | **Evidence Class:** `{r['evidence_class']}`",
            f"- **Prediction:** {r['quantitative_prediction']}",
            f"- **Observation that refutes it:** {r['refuting_observation']}",
            "",
        ]
    lines += [
        "## Per-Member Leave-One-Out Dropout Table (Measurement #6)",
        "Full `30`-row table: [step12_06_meas6_per_member_dropouts.tsv](step12_06_meas6_per_member_dropouts.tsv).",
        "",
        "| Consortium | Mode | Dropped | SteadyCom Retained % | Status | SPOF (post-9.11) | Stage 11b `t=6 h` KO |",
        "|---|---|---|---:|---|---|---|",
    ]
    for d in drop_rows:
        lines.append(f"| `{d['consortium_id']}` | {d['mode']} | `−{d['dropped_member']}` | `{d['steadycom_CH4_retained_pct']}` | {d['steadycom_status']} | `{d['is_SPOF_post911']}` | `{d['stage11b_t6h_KO_retained']}` |")
    lines.append("")
    (OUT_DIR / "step12_06_falsification_plan.md").write_text("\n".join(lines), encoding="utf-8")

    audit = [
        "Stage 12 — Step 12.6 Falsification Plan Audit (v2 Remediated)",
        "=============================================================",
        f"Timestamp (UTC): {datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}",
        f"Ordered bench measurements: {len(rows)}/7",
        f"Per-member Meas. #6 dropout predictions written: {len(drop_rows)} rows",
        f"02154 -mac SteadyCom retained: {mac_row['steadycom_CH4_retained_pct']} (NOT 0.9037 mean R!); Stage 11b t=6h KO: {mac_row['stage11b_t6h_KO_retained']}",
        "Meas. #2 (02154 Ac-only), Meas. #4 (box vs uncalibrated spikes), Meas. #7 (0.0003 tie + NO p-value) all clarified.",
        "STATUS: DONE (v2 remediated; documentation only, no simulation)",
    ]
    AUDIT_PATH.write_text("\n".join(audit) + "\n", encoding="utf-8")
    print("\n".join(audit))


if __name__ == "__main__":
    main()
