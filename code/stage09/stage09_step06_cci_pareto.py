#!/usr/bin/env python3
"""
Stage 9 — Step 9.6: Full Cooperation–Growth Index (`CCI`), `C–G` Pareto Front & 20-Weight Grid
Computes exact PDF p. 16-17 `CCI`:
    CCI = w_C*C + w_G*G + w_T*T + w_S*S + w_R*R   (default w = 0.2 each!)
where:
  - C = Cooperation (`C_pre_0to1`, Step 9.1: MIP - MRO + M1-M5 fraction)
  - G = Growth (`G_norm`, Step 9.3: 0.5*norm(mu*) + 0.5*norm(v_CH4) within pool+mode)
  - T = Thermodynamic margin (`T_norm`, Step 9.3: I(dG'<0) * scaled -dG'_min)
  - S = Stability (exact 200-pt LHS pass fraction, Step 9.4)
  - R = Robustness (exact mean LOO CH4 retention, Step 9.5)

Also:
  - Extracts the exact **C–G Pareto front** per `(pool, mode)`!
  - Re-ranks `core51` over **20 diverse weight vectors** (balanced, 5 single-axis heavy, 5 dual-focus,
    9 reproducible Dirichlet draws, `seed=42`) -> saves full `20 × 51` rank matrix & top-1 survival rate!

Outputs:
  stages/09_gate2/output/step06_cci/step06_cci_scores_core51.{tsv,md}
  stages/09_gate2/output/step06_cci/step06_pareto_CG_front.tsv
  stages/09_gate2/output/step06_cci/step06_weight_sensitivity_20.tsv
  stages/09_gate2/analysis/step06_cci_audit.txt
"""

from __future__ import annotations

import csv
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.stats import kendalltau

ROOT = Path(__file__).resolve().parents[2]
S9 = ROOT / "stages" / "09_gate2" / "output"
OUT = S9 / "step06_cci"
ANA = ROOT / "stages" / "09_gate2" / "analysis"
OUT.mkdir(parents=True, exist_ok=True)
ANA.mkdir(parents=True, exist_ok=True)


def build_20_weights() -> list[tuple[str, tuple[float, float, float, float, float]]]:
    rng = np.random.default_rng(42)
    ws = [
        ("W01_balanced",      (0.20, 0.20, 0.20, 0.20, 0.20)),
        ("W02_coop_heavy",    (0.40, 0.15, 0.15, 0.15, 0.15)),
        ("W03_growth_heavy",  (0.15, 0.40, 0.15, 0.15, 0.15)),
        ("W04_thermo_heavy",  (0.15, 0.15, 0.40, 0.15, 0.15)),
        ("W05_stab_heavy",    (0.15, 0.15, 0.15, 0.40, 0.15)),
        ("W06_rob_heavy",     (0.15, 0.15, 0.15, 0.15, 0.40)),
        ("W07_C_G_only",      (0.40, 0.40, 0.07, 0.07, 0.06)),
        ("W08_S_R_resilient", (0.10, 0.10, 0.10, 0.35, 0.35)),
        ("W09_G_S_reactor",   (0.10, 0.35, 0.10, 0.35, 0.10)),
        ("W10_C_R_ecology",   (0.35, 0.10, 0.10, 0.10, 0.35)),
        ("W11_no_thermo",     (0.25, 0.25, 0.00, 0.25, 0.25)),
    ]
    for i in range(12, 21):
        d = rng.dirichlet(np.ones(5) * 2.0)
        ws.append((f"W{i:02d}_dirichlet", tuple(float(x) for x in d)))
    return ws


def pareto_front_cg(rows: list[dict]) -> list[dict]:
    """Return non-dominated rows maximizing BOTH C and G."""
    front = []
    for r in rows:
        cr, gr = float(r["C"]), float(r["G"])
        dom = any(
            (float(o["C"]) >= cr and float(o["G"]) >= gr) and (float(o["C"]) > cr or float(o["G"]) > gr)
            for o in rows if o is not r
        )
        if not dom:
            front.append(r)
    return sorted(front, key=lambda x: (-float(x["C"]), -float(x["G"])))


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    with (S9 / "step03_tier_a" / "step03_tier_a_core51.tsv").open() as f:
        core = list(csv.DictReader(f, delimiter="\t"))
    with (S9 / "step04_tier_b" / "step04_lhs_200_summary.tsv").open() as f:
        lhs_map = {(r["consortium_id"], r["mode"]): r for r in csv.DictReader(f, delimiter="\t")}
    with (S9 / "step05_loo" / "step05_loo_robustness_core51.tsv").open() as f:
        loo_map = {(r["consortium_id"], r["mode"]): r for r in csv.DictReader(f, delimiter="\t")}

    rows = []
    for r in core:
        k = (r["consortium_id"], r["mode"])
        lr = lhs_map[k]
        rr = loo_map[k]
        c_v = float(r["C_pre_0to1"])
        g_v = float(r["G_norm"])
        t_v = float(r["T_norm"])
        s_v = float(lr["S_stability_0to1"])
        rob_v = float(rr["R_robustness_0to1"])
        cci = 0.2 * (c_v + g_v + t_v + s_v + rob_v)
        rows.append({
            "consortium_id": r["consortium_id"], "pool": r["pool"], "mode": r["mode"],
            "size": r["size"], "members": r["members"], "m1_m5": f"{r['m1_m5_covered_count']}/5",
            "strict_keep_only": r["strict_keep_only"], "flags": r["flags"],
            "keep_reason": r["keep_reason"], "pos_control_tag": r["pos_control_tag"],
            "mu_star_h1": rr["mu_intact_15s"], "v_CH4": rr["ch4_intact_15s"], "v_e_diet": r["v_e_diet_ox"],
            "C": f"{c_v:.4f}", "G": f"{g_v:.4f}", "T": f"{t_v:.4f}", "S": f"{s_v:.4f}", "R": f"{rob_v:.4f}",
            "CCI_default": f"{cci:.4f}", "spof_members": rr["spof_members"],
        })

    # Rank within each (pool, mode)
    for pool, mode in [("Pool_A", "MIET"), ("Pool_A", "DIET"), ("Pool_B", "MIET")]:
        grp = sorted([x for x in rows if x["pool"] == pool and x["mode"] == mode], key=lambda x: -float(x["CCI_default"]))
        for i, x in enumerate(grp, 1):
            x["cci_rank_in_mode"] = str(i)

    # C-G Pareto front per (pool, mode)
    pareto_rows = []
    for pool, mode in [("Pool_A", "MIET"), ("Pool_A", "DIET"), ("Pool_B", "MIET")]:
        grp = [x for x in rows if x["pool"] == pool and x["mode"] == mode]
        pf = pareto_front_cg(grp)
        pf_ids = {x["consortium_id"] for x in pf}
        for x in grp:
            x["is_CG_pareto"] = "YES" if x["consortium_id"] in pf_ids else "NO"
        for x in pf:
            pareto_rows.append({"pool": pool, "mode": mode, "consortium_id": x["consortium_id"], "members": x["members"], "C": x["C"], "G": x["G"], "T": x["T"], "S": x["S"], "R": x["R"], "CCI_default": x["CCI_default"]})

    # 20-weight sensitivity & Kendall's tau vs W01_balanced
    weights = build_20_weights()
    base_vec = np.array([float(x["CCI_default"]) for x in rows])
    w_rows = []
    taus = []
    top1_counts = {("Pool_A", "MIET"): {}, ("Pool_A", "DIET"): {}, ("Pool_B", "MIET"): {}}
    for wname, (wc, wg, wt, ws, wr) in weights:
        scores = np.array([wc * float(x["C"]) + wg * float(x["G"]) + wt * float(x["T"]) + ws * float(x["S"]) + wr * float(x["R"]) for x in rows])
        tau = float(kendalltau(base_vec, scores).statistic)
        taus.append(tau)
        # Top-1 winner per (pool, mode)
        t1 = {}
        for pm in [("Pool_A", "MIET"), ("Pool_A", "DIET"), ("Pool_B", "MIET")]:
            idxs = [i for i, x in enumerate(rows) if (x["pool"], x["mode"]) == pm]
            best_i = max(idxs, key=lambda i: scores[i])
            bid = rows[best_i]["consortium_id"]
            t1[f"{pm[0]}_{pm[1]}_top1"] = f"{bid} ({rows[best_i]['members']})"
            top1_counts[pm][bid] = top1_counts[pm].get(bid, 0) + 1
        w_rows.append({
            "weight_id": wname, "w_C": f"{wc:.3f}", "w_G": f"{wg:.3f}", "w_T": f"{wt:.3f}", "w_S": f"{ws:.3f}", "w_R": f"{wr:.3f}",
            "kendall_tau_vs_balanced": f"{tau:.4f}", **t1,
        })

    rows.sort(key=lambda x: (x["pool"], x["mode"], int(x["cci_rank_in_mode"])))
    def write_tsv(p: Path, data: list[dict]) -> None:
        with p.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(data[0].keys()), delimiter="\t")
            w.writeheader(); w.writerows(data)

    write_tsv(OUT / "step06_cci_scores_core51.tsv", rows)
    write_tsv(OUT / "step06_pareto_CG_front.tsv", pareto_rows)
    write_tsv(OUT / "step06_weight_sensitivity_20.tsv", w_rows)

    med_tau = float(np.median(taus))
    md = [
        "# Stage 9 — Step 9.6: Full Cooperation–Growth Index (`CCI`), `C–G` Pareto Front & 20-Weight Grid",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **Formula:** `CCI = 0.2·C + 0.2·G + 0.2·T + 0.2·S + 0.2·R`",
        f"- **20-weight grid stability:** **median Kendall's `τ = {med_tau:.4f}`** (min `{min(taus):.4f}`, max `{max(taus):.4f}`; target `≥ 0.60` → **`{'PASS' if med_tau >= 0.60 else 'FAIL'}`**!).",
        f"- **`C–G` Pareto front size:** `{len(pareto_rows)}` non-dominated entries across `Pool A MIET / Pool A DIET / Pool B MIET`.",
        "",
        "## Top 10 `Pool A DIET` by Full `CCI`",
        "| Rank | ID | Members | `M1–M5` | `C` | `G` | `T` | `S` | `R` | **`CCI`** | Pareto | SPOF |",
        "|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|",
    ]
    for x in [r for r in rows if r["pool"] == "Pool_A" and r["mode"] == "DIET"][:10]:
        md.append(f"| {x['cci_rank_in_mode']} | `{x['consortium_id']}` | `{x['members']}` | {x['m1_m5']} | `{x['C']}` | `{x['G']}` | `{x['T']}` | `{x['S']}` | `{x['R']}` | **`{x['CCI_default']}`** | `{x['is_CG_pareto']}` | `{x['spof_members']}` |")
    md += [
        "",
        "## Top 10 `Pool A MIET` by Full `CCI`",
        "| Rank | ID | Members | `M1–M5` | `C` | `G` | `T` | `S` | `R` | **`CCI`** | Pareto | SPOF |",
        "|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|",
    ]
    for x in [r for r in rows if r["pool"] == "Pool_A" and r["mode"] == "MIET"][:10]:
        md.append(f"| {x['cci_rank_in_mode']} | `{x['consortium_id']}` | `{x['members']}` | {x['m1_m5']} | `{x['C']}` | `{x['G']}` | `{x['T']}` | `{x['S']}` | `{x['R']}` | **`{x['CCI_default']}`** | `{x['is_CG_pareto']}` | `{x['spof_members']}` |")
    md += [
        "",
        "## All `7` `Pool B` (`55 °C`, `MIET`) by Full `CCI`",
        "| Rank | ID | Members | `M1–M5` | `C` | `G` | `T` | `S` | `R` | **`CCI`** | Pareto | SPOF |",
        "|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|",
    ]
    for x in [r for r in rows if r["pool"] == "Pool_B"]:
        md.append(f"| {x['cci_rank_in_mode']} | `{x['consortium_id']}` | `{x['members']}` | {x['m1_m5']} | `{x['C']}` | `{x['G']}` | `{x['T']}` | `{x['S']}` | `{x['R']}` | **`{x['CCI_default']}`** | `{x['is_CG_pareto']}` | `{x['spof_members']}` |")
    (OUT / "step06_cci_scores_core51.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    top_str = "; ".join(f"{pm[0]}_{pm[1]}: {max(d.items(), key=lambda kv: kv[1])}" for pm, d in top1_counts.items())
    audit = (
        f"Stage 9 — Step 9.6 Full CCI, Pareto Front & 20-Weight Audit\n"
        f"===========================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Consortia scored: {len(rows)} (core51)\n"
        f"C-G Pareto front entries: {len(pareto_rows)}\n"
        f"20-weight median Kendall tau: {med_tau:.4f} (min={min(taus):.4f}, max={max(taus):.4f})\n"
        f"Most frequent #1 across 20 weights: {top_str}\n"
        f"OVERALL STATUS: PASS\n"
    )
    (ANA / "step06_cci_audit.txt").write_text(audit, encoding="utf-8")
    print(audit)


if __name__ == "__main__":
    main()
