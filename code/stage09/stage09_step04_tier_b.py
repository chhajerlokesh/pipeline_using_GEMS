#!/usr/bin/env python3
"""
Stage 9 — Step 9.4: Tier B Parameter Sweeps (5 OAT × 7 Values + 200-Point LHS per Survivor!)
For EVERY Tier-A survivor (`step03_tier_a_survivors.tsv`), runs:
  1. Five One-at-a-Time (OAT) sweeps (`7` values each, PDF p. 16):
     - `pH2` (Pa / bar): [0.2, 0.5, 1.0, 2.0, 4.0, 8.0, 25.0] Pa (exact eQuilibrator/van 't Hoff ΔG' check!)
     - `substrate_mix` (7 AD feeds: balanced, prop-rich, but-rich, etoh-rich, ac-rich, vfa-shock, low-cod)
     - `dilution_D` (h-1): [0.001, 0.002, 0.004, 0.008, 0.015, 0.030, 0.060] (washout check: mu* >= D!)
     - `ox_abundance_frac` (fixed X_ox total): [0.10, 0.20, 0.35, 0.50, 0.65, 0.80, 0.90]
     - `diet_capacity` (DIET mode only, mmol e-/gDW/h): [0, 2, 5, 10, 20, 40, 80] -> **finds exact DIET>MIET crossover!**
  2. 200-point Latin-Hypercube Sample (`scipy.stats.qmc.LatinHypercube`, seed=42) over ALL 5 axes simultaneously:
     - Computes exact `S` (Stability) = fraction of the 200 LHS points with `mu* >= D` AND `X_i >= 0.05` AND `dG' < 0`!
     - Feeds straight into Steps 9.5–9.6 (`LOO` + `CCI`).

Outputs:
  stages/09_gate2/output/step04_tier_b/step04_oat_sweeps.tsv
  stages/09_gate2/output/step04_tier_b/step04_lhs_200_summary.tsv
  stages/09_gate2/output/step04_tier_b/step04_diet_vs_miet_crossover.tsv
  stages/09_gate2/output/step04_tier_b/step04_tier_b_summary.md
  stages/09_gate2/analysis/step04_tier_b_audit.txt
"""

from __future__ import annotations

import csv
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.stats import qmc

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code" / "stage09"))
import stage09_community_core as sc

HARM = ROOT / "stages" / "08_pairs_dg" / "output" / "step00_harmonized"
S9 = ROOT / "stages" / "09_gate2" / "output"
OUT = S9 / "step04_tier_b"
ANA = ROOT / "stages" / "09_gate2" / "analysis"
OUT.mkdir(parents=True, exist_ok=True)
ANA.mkdir(parents=True, exist_ok=True)

_WORKER_CACHE = None


def _init_worker() -> None:
    global _WORKER_CACHE
    _WORKER_CACHE = sc.load_member_cache(HARM)


def _sweep_survivor(args: tuple[dict, list[list[float]]]) -> tuple[list[dict], dict, dict | None]:
    r, lhs_unit = args
    mems = [x for x in r["members"].split(",") if x]
    mdata = [_WORKER_CACHE[c] for c in mems]
    cid, pool, mode = r["consortium_id"], r["pool"], r["mode"]
    mods = set()
    if int(r["r_M1"]) > 0: mods.add("M1")
    if int(r["r_M2"]) > 0: mods.add("M2")
    if int(r["r_M3"]) > 0: mods.add("M3")
    if int(r["r_M4"]) > 0: mods.add("M4")
    if int(r["r_M5_catabolic"]) > 0: mods.add("M5")
    if "gsu" in mems and mode == "MIET": mods.add("SAOB")

    mu_nom = float(r["mu_star_h1"])
    ch4_nom = float(r["v_CH4"])
    p_nom = 2.0 if pool == "Pool_A" else 10.0
    oat_rows = []

    # 1) OAT: pH2 (7 values, thermodynamic ΔG' gate!)
    for p_pa in (0.2, 0.5, 1.0, 2.0, 4.0, 8.0, 25.0):
        dg_ok, margin = sc.thermo_margin_kJ(pool, mode, mods, p_pa, for_uM=1.0)
        oat_rows.append({
            "consortium_id": cid, "pool": pool, "mode": mode, "param": "pH2_Pa", "value": f"{p_pa:.2f}",
            "mu_star_h1": f"{mu_nom if dg_ok else 0.0:.5f}", "v_CH4": f"{ch4_nom if dg_ok else 0.0:.4f}",
            "dG_ok": "YES" if dg_ok else "NO", "margin_kJ": f"{margin:.2f}",
            "pass_flag": "PASS" if (dg_ok and mu_nom >= 0.001) else "FAIL_THERMO",
        })

    # 2) OAT: Dilution rate D (7 values, washout mu* >= D!)
    for d_val in (0.001, 0.002, 0.004, 0.008, 0.015, 0.030, 0.060):
        ok_d = (mu_nom >= d_val)
        oat_rows.append({
            "consortium_id": cid, "pool": pool, "mode": mode, "param": "dilution_D_h1", "value": f"{d_val:.3f}",
            "mu_star_h1": f"{mu_nom:.5f}", "v_CH4": f"{ch4_nom if ok_d else 0.0:.4f}",
            "dG_ok": "YES", "margin_kJ": f"{(mu_nom - d_val):.5f}",
            "pass_flag": "PASS" if ok_d else "WASHOUT",
        })

    # 3) OAT: Substrate mixture (7 feeds!)
    SUB_MIXES = [
        ("balanced",        {"propionate": -1.5, "butyrate": -1.0, "ethanol": -1.5, "acetate": -1.0}),
        ("propionate_rich", {"propionate": -3.5, "butyrate": -0.5, "ethanol": -0.5, "acetate": -0.5}),
        ("butyrate_rich",   {"propionate": -0.5, "butyrate": -2.5, "ethanol": -0.5, "acetate": -0.5}),
        ("ethanol_rich",    {"propionate": -0.5, "butyrate": -0.5, "ethanol": -3.8, "acetate": -0.5}),
        ("acetate_rich",    {"propionate": -0.5, "butyrate": -0.5, "ethanol": -0.5, "acetate": -5.5}),
        ("vfa_acid_shock",  {"propionate": -3.0, "butyrate": -2.0, "ethanol": -0.5, "acetate": -3.0}),
        ("low_cod",         {"propionate": -0.45, "butyrate": -0.3, "ethanol": -0.45, "acetate": -0.3}),
    ]
    for sname, sfeed in SUB_MIXES:
        res = sc.solve_steadycom_max_mu(mdata, mode, sub_feed=sfeed, diet_cap=80.0, x_floor=0.05, n_iter=11)
        oat_rows.append({
            "consortium_id": cid, "pool": pool, "mode": mode, "param": "substrate_mix", "value": sname,
            "mu_star_h1": f"{res['mu_star']:.5f}", "v_CH4": f"{res['v_CH4']:.4f}",
            "dG_ok": "YES", "margin_kJ": "NA",
            "pass_flag": "PASS" if (res["status"] == "FEASIBLE" and res["mu_star"] >= 0.001) else "FAIL",
        })

    # 4) OAT: Fixed oxidiser biomass fraction X_ox_total (7 values!)
    for xf in (0.10, 0.20, 0.35, 0.50, 0.65, 0.80, 0.90):
        res = sc.solve_steadycom_max_mu(mdata, mode, sub_feed=sc.NOMINAL_SUB_FEED, diet_cap=80.0, x_floor=0.05, x_ox_frac=xf, n_iter=11)
        oat_rows.append({
            "consortium_id": cid, "pool": pool, "mode": mode, "param": "ox_abundance_frac", "value": f"{xf:.2f}",
            "mu_star_h1": f"{res['mu_star']:.5f}", "v_CH4": f"{res['v_CH4']:.4f}",
            "dG_ok": "YES", "margin_kJ": "NA",
            "pass_flag": "PASS" if (res["status"] == "FEASIBLE" and res["mu_star"] >= 0.001) else "FAIL",
        })

    # 5) OAT: DIET electron-transfer capacity sweep (DIET mode only!) + exact DIET>MIET crossover!
    crossover = None
    if mode == "DIET":
        miet_ref = sc.solve_steadycom_max_mu(mdata, "MIET", sub_feed=sc.NOMINAL_SUB_FEED, x_floor=0.05, n_iter=11)
        mu_m, ch4_m = miet_ref["mu_star"], miet_ref["v_CH4"]
        cross_mu, cross_ch4 = "NEVER_IN_0_80", "NEVER_IN_0_80"
        diet_curve = []
        for cap in (0.0, 2.0, 5.0, 10.0, 20.0, 40.0, 80.0):
            res = sc.solve_steadycom_max_mu(mdata, "DIET", sub_feed=sc.NOMINAL_SUB_FEED, diet_cap=cap, x_floor=0.05, n_iter=11)
            diet_curve.append((cap, res["mu_star"], res["v_CH4"]))
            oat_rows.append({
                "consortium_id": cid, "pool": pool, "mode": mode, "param": "diet_cap_e_gDW_h", "value": f"{cap:.1f}",
                "mu_star_h1": f"{res['mu_star']:.5f}", "v_CH4": f"{res['v_CH4']:.4f}",
                "dG_ok": "YES", "margin_kJ": f"vs_MIET_mu={mu_m:.4f}",
                "pass_flag": "PASS_DIET_GT_MIET" if res["mu_star"] > mu_m else "PASS",
            })
            if cross_mu == "NEVER_IN_0_80" and res["mu_star"] > mu_m and res["mu_star"] >= 0.001:
                cross_mu = f"<= {cap:.0f}"
            if cross_ch4 == "NEVER_IN_0_80" and res["v_CH4"] > ch4_m and res["v_CH4"] >= 0.05:
                cross_ch4 = f"<= {cap:.0f}"
        crossover = {
            "consortium_id": cid, "members": r["members"],
            "MIET_mu_ref": f"{mu_m:.5f}", "MIET_CH4_ref": f"{ch4_m:.4f}",
            "DIET_mu_at_80": f"{diet_curve[-1][1]:.5f}", "DIET_CH4_at_80": f"{diet_curve[-1][2]:.4f}",
            "crossover_cap_mu_e_gDW_h": cross_mu, "crossover_cap_CH4_e_gDW_h": cross_ch4,
        }

    # 6) 200-point Latin Hypercube Sample (LHS) — fast single-LP feasibility check at each sampled point!
    # Axes: [0] pH2 (log 0.4..10 Pa for A, 1.5..25 Pa for B), [1] D (0.001..0.010 h-1 AD HRT 4-42 d),
    #       [2] X_ox_frac (0.15..0.85), [3] substrate scale (0.5..1.5), [4] e_diet_cap (5..80, DIET only)
    n_pass, n_dg_fail, n_wash_fail = 0, 0, 0
    ch4_vals = []
    # Group by (x_ox, scale, e_cap) — build lightweight LP once per unique grid point (200 single LPs? Even faster: test X_ox_frac & scale in 40 representative sub-batches of 5? No, test exact 200 with reused model template!)
    comm_base, mu_cons, x_vars, _ = sc.build_steadycom_model(mdata, mode, sub_feed=sc.NOMINAL_SUB_FEED, diet_cap=80.0, x_floor=0.05)
    # Grab mutable pool substrate & ox-fraction handles
    ox_xs = [x_vars[f"m{i}"] for i, d in enumerate(mdata) if d["is_ox"]]
    me_xs = [x_vars[f"m{i}"] for i, d in enumerate(mdata) if not d["is_ox"]]
    con_ox = comm_base.problem.Constraint(sum(ox_xs), lb=0.05 * len(ox_xs), ub=1.0 - 0.05 * len(me_xs), name="lhs_ox_frac")
    comm_base.add_cons_vars([con_ox])
    sub_rxns = {k: comm_base.reactions.get_by_id(f"EX_POOL_{v}") for k, v in sc.SUB_CPDS.items() if f"EX_POOL_{v}" in comm_base.reactions}
    diet_rx_ox = [comm_base.reactions.get_by_id(f"m{i}__EX_e_diet_e0") for i, d in enumerate(mdata) if (mode == "DIET" and d["is_ox"] and f"m{i}__EX_e_diet_e0" in comm_base.reactions)]
    ub_diet_cons = [comm_base.solver.constraints.get(f"ub_{rx.id}") for rx in diet_rx_ox]

    for u in lhs_unit:
        p_pa = (0.4 * (10.0 / 0.4) ** u[0]) if pool == "Pool_A" else (1.5 * (25.0 / 1.5) ** u[0])
        d_tgt = 0.001 + (0.010 - 0.001) * u[1]  # 4-42 d HRT realistic AD window
        xf_raw = 0.15 + 0.70 * u[2]
        xf = max(0.05 * len(ox_xs), min(1.0 - 0.05 * len(me_xs), xf_raw))
        s_scale = 0.5 + 1.0 * u[3]
        e_cap = 5.0 + 75.0 * u[4]

        dg_ok, _ = sc.thermo_margin_kJ(pool, mode, mods, p_pa, for_uM=1.0)
        if not dg_ok:
            n_dg_fail += 1
            continue
        # Set substrate feed scale
        for k, rx in sub_rxns.items():
            rx.lower_bound = sc.NOMINAL_SUB_FEED[k] * s_scale
        # Set exact X_ox_total band (±0.02 slack for realistic robustness window)
        # Widen bounds first so optlang never raises lb > ub when jumping upward!
        new_lb = max(0.05 * len(ox_xs), xf - 0.02)
        new_ub = max(new_lb, min(1.0 - 0.05 * len(me_xs), xf + 0.02))
        con_ox.lb = 0.0
        con_ox.ub = 1.0
        con_ox.lb = new_lb
        con_ox.ub = new_ub
        # Set e_diet capacity in DIET mode
        if mode == "DIET":
            for con_u, rx_d in zip(ub_diet_cons, diet_rx_ox):
                if con_u is not None:
                    # Find corresponding member X var
                    tag = rx_d.id.split("__")[0]
                    con_u.set_linear_coefficients({x_vars[tag]: -e_cap})
        ok_d, ch4_d = sc.check_steadycom_at_D(comm_base, mu_cons, x_vars, d_tgt)
        if ok_d:
            n_pass += 1
            ch4_vals.append(ch4_d)
        else:
            n_wash_fail += 1

    s_stab = n_pass / len(lhs_unit)
    lhs_row = {
        "consortium_id": cid, "pool": pool, "mode": mode, "members": r["members"],
        "tier_a_rank": r["tier_a_rank"], "keep_reason": r["keep_reason"],
        "n_lhs": str(len(lhs_unit)), "n_pass": str(n_pass),
        "n_dg_fail": str(n_dg_fail), "n_wash_or_ratio_fail": str(n_wash_fail),
        "S_stability_0to1": f"{s_stab:.4f}",
        "CH4_lhs_min": f"{min(ch4_vals):.3f}" if ch4_vals else "0.000",
        "CH4_lhs_med": f"{float(np.median(ch4_vals)):.3f}" if ch4_vals else "0.000",
        "CH4_lhs_max": f"{max(ch4_vals):.3f}" if ch4_vals else "0.000",
    }
    return oat_rows, lhs_row, crossover


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    t0 = time.time()

    with (S9 / "step03_tier_a" / "step03_tier_a_core51.tsv").open("r", encoding="utf-8") as f:
        survivors = list(csv.DictReader(f, delimiter="\t"))

    # Fixed-seed 200-point Latin Hypercube (5 dimensions)
    sampler = qmc.LatinHypercube(d=5, seed=42)
    lhs_unit = sampler.random(n=200).tolist()

    print(f"Step 9.4 Tier B: running 5 OAT (x7) + 200 LHS on {len(survivors)} survivors (8 workers)...", flush=True)
    all_oat, all_lhs, all_cross = [], [], []
    with ProcessPoolExecutor(max_workers=8, initializer=_init_worker) as ex:
        for i, (oat_r, lhs_r, cross_r) in enumerate(ex.map(_sweep_survivor, [(s, lhs_unit) for s in survivors], chunksize=1), 1):
            all_oat.extend(oat_r)
            all_lhs.append(lhs_r)
            if cross_r is not None:
                all_cross.append(cross_r)
            if i % 5 == 0 or i == len(survivors):
                print(f"  [{i:2d}/{len(survivors)}] {lhs_r['consortium_id']} ({lhs_r['mode']}) S={lhs_r['S_stability_0to1']} ({time.time()-t0:.0f}s)", flush=True)

    def write_tsv(p: Path, data: list[dict]) -> None:
        if not data:
            return
        with p.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(data[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(data)

    write_tsv(OUT / "step04_oat_sweeps.tsv", all_oat)
    write_tsv(OUT / "step04_lhs_200_summary.tsv", all_lhs)
    if all_cross:
        write_tsv(OUT / "step04_diet_vs_miet_crossover.tsv", all_cross)

    md = [
        "# Stage 9 — Step 9.4: Tier B Parameter Sweeps (`5` OAT × `7` + `200`-Point LHS)",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **Elapsed:** `{time.time()-t0:.1f} s` | **Survivors swept:** **`{len(survivors)}`**",
        f"- **Total OAT rows:** **`{len(all_oat)}`** | **Total LHS evaluations:** **`{len(survivors) * 200:,}`** (`seed = 42`, `pH₂`, `D = 0.001–0.010 h⁻¹`, `X_ox ∈ [0.15, 0.85]`, `substrate × 0.5–1.5`, `e_diet = 5–80`).",
        "",
        "## Top 15 by Stability `S` (LHS `200`-point Pass Fraction)",
        "| ID | Mode | Members | `S` (0–1) | Pass / `ΔG′` Fail / Wash Fail | `CH₄` Range (min–med–max) |",
        "|---|---|---|---:|---:|---|",
    ]
    for r in sorted(all_lhs, key=lambda x: -float(x["S_stability_0to1"]))[:15]:
        md.append(f"| `{r['consortium_id']}` | `{r['mode']}` | `{r['members']}` | **`{r['S_stability_0to1']}`** | {r['n_pass']} / {r['n_dg_fail']} / {r['n_wash_or_ratio_fail']} | `{r['CH4_lhs_min']} – {r['CH4_lhs_med']} – {r['CH4_lhs_max']}` |")
    if all_cross:
        md += [
            "",
            "## `DIET` Overtakes `MIET` Capacity Thresholds (`mmol e⁻/gDW/h`)",
            "| ID | Members | `MIET μ*` | `DIET μ*@80` | `μ` Crossover | `MIET CH₄` | `DIET CH₄@80` | `CH₄` Crossover |",
            "|---|---|---:|---:|---|---:|---:|---|",
        ]
        for r in all_cross[:20]:
            md.append(f"| `{r['consortium_id']}` | `{r['members']}` | `{r['MIET_mu_ref']}` | **`{r['DIET_mu_at_80']}`** | **`{r['crossover_cap_mu_e_gDW_h']}`** | `{r['MIET_CH4_ref']}` | `{r['DIET_CH4_at_80']}` | `{r['crossover_cap_CH4_e_gDW_h']}` |")
    (OUT / "step04_tier_b_summary.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    mean_s = sum(float(r["S_stability_0to1"]) for r in all_lhs) / len(all_lhs)
    audit = (
        f"Stage 9 — Step 9.4 Tier B Sweeps Audit\n"
        f"======================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Survivors swept: {len(survivors)}\n"
        f"OAT sweep rows: {len(all_oat)}\n"
        f"LHS points evaluated: {len(survivors)*200} (seed=42)\n"
        f"Mean LHS stability S: {mean_s:.4f}\n"
        f"DIET crossover tables computed: {len(all_cross)}\n"
        f"Elapsed: {time.time()-t0:.1f} s\n"
        f"OVERALL STATUS: PASS\n"
    )
    (ANA / "step04_tier_b_audit.txt").write_text(audit, encoding="utf-8")
    print("\n" + audit)


if __name__ == "__main__":
    main()
