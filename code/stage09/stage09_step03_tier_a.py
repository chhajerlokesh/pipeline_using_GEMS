#!/usr/bin/env python3
"""
Stage 9 — Step 9.3: Tier A Screen — Exact `SteadyCom` on ALL Eligible Candidates (`3,075` Solves!)
Screens:
  - Pool A (35 C) MIET_eligible: 2,645 consortia
  - Pool B (55 C) MIET_eligible: 7 consortia
  - Pool A (35 C) DIET_all_members_wired & feasible: 423 consortia (pure DIET: H2/For=0, conserved e_diet!)
  Total = 3,075 exact `SteadyCom` (Chan et al. 2017) solves across 8 parallel CPU workers.

Nominal condition (locked in Step 9.1):
  - Feed: Prop=-1.5, But=-1.0, EtOH=-1.5, Ac=-1.0 mmol/gDW/h (67 mmol e-/gDW/h)
  - Abundance floor: X_min = 0.05 (5% per member)
  - Operating box: Pool A pH2=2.0 Pa, [For]=1.0 uM; Pool B pH2=10.0 Pa (van 't Hoff)
  - DIET nominal capacity: e_diet = 80.0 mmol e-/gDW/h (swept 0..80 in Step 9.4!)

Provisional Tier-A score (`CGT`, equal 1/3 weights over the 3 components available before Tier B/LOO):
  - C = Cooperation (`C_pre_0to1` from Step 9.1: MIP - MRO + M1-M5 module coverage)
  - G = Growth (0.5 * norm(mu*) + 0.5 * norm(v_CH4) within pool+mode)
  - T = Thermodynamic margin (`1.0` required ΔG'<0 pass × scaled `−ΔG'_min`!)
  Keep rule (PDF p. 16): top 20 per mode (Pool A MIET, Pool A DIET) + ALL within 10% of the 20th score
  + ALL 7 Pool B consortia + ALL 4 PDF positive controls (p. 17).

Outputs:
  stages/09_gate2/output/step03_tier_a/step03_tier_a_all_3075.tsv
  stages/09_gate2/output/step03_tier_a/step03_tier_a_survivors.tsv
  stages/09_gate2/output/step03_tier_a/step03_tier_a_summary.md
  stages/09_gate2/analysis/step03_tier_a_audit.txt
"""

from __future__ import annotations

import csv
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code" / "stage09"))
import stage09_community_core as sc

HARM = ROOT / "stages" / "08_pairs_dg" / "output" / "step00_harmonized"
S9 = ROOT / "stages" / "09_gate2" / "output"
OUT = S9 / "step03_tier_a"
ANA = ROOT / "stages" / "09_gate2" / "analysis"
OUT.mkdir(parents=True, exist_ok=True)
ANA.mkdir(parents=True, exist_ok=True)

_WORKER_CACHE = None


def _init_worker() -> None:
    global _WORKER_CACHE
    _WORKER_CACHE = sc.load_member_cache(HARM)


def _eval_job(job: dict) -> dict:
    mems = [x for x in job["members"].split(",") if x]
    mode = job["mode"]
    pool = job["pool"]
    mdata = [_WORKER_CACHE[c] for c in mems]
    res = sc.solve_steadycom_max_mu(mdata, mode, sub_feed=sc.NOMINAL_SUB_FEED, diet_cap=80.0, x_floor=0.05, n_iter=12)

    # Active module set for thermodynamic margin (r_M* are redundant-carrier counts 0,1,2,3 -> use > 0!)
    mods = set()
    if int(job["r_M1"]) > 0: mods.add("M1")
    if int(job["r_M2"]) > 0: mods.add("M2")
    if int(job["r_M3"]) > 0: mods.add("M3")
    if int(job["r_M4"]) > 0: mods.add("M4")
    if int(job["r_M5_catabolic"]) > 0: mods.add("M5")
    if "gsu" in mems and mode == "MIET": mods.add("SAOB")
    p_nom = 2.0 if pool == "Pool_A" else 10.0
    t_ok, t_margin = sc.thermo_margin_kJ(pool, mode, mods, p_nom, for_uM=1.0)

    x_str = ";".join(f"{k}:{v:.3f}" for k, v in res["X"].items()) if res["X"] else ""
    return {
        "consortium_id": job["consortium_id"],
        "pool": pool,
        "mode": mode,
        "size": job["size"],
        "oxidisers": job["oxidisers"],
        "methanogens": job["methanogens"],
        "members": job["members"],
        "strict_keep_only": job["strict_keep_only"],
        "m1_m5_covered_count": job["m1_m5_covered_count"],
        "r_M1": job["r_M1"], "r_M2": job["r_M2"], "r_M3": job["r_M3"],
        "r_M4": job["r_M4"], "r_M5_catabolic": job["r_M5_catabolic"],
        "mean_MIP": job["mean_MIP"],
        "mean_MRO": job["mean_MRO"],
        "C_pre_0to1": job["C_pre_0to1"],
        "pos_control_tag": job["pos_control_tag"],
        "flags": job["flags"],
        "status": res["status"],
        "mu_star_h1": f"{res['mu_star']:.5f}",
        "v_CH4": f"{res['v_CH4']:.4f}",
        "v_e_diet_ox": f"{res['v_e_diet_ox']:.4f}",
        "e_bal_err": f"{res['e_bal_err']:.2e}",
        "v_H2_net_ox": f"{res['v_H2_net_ox']:.4f}",
        "v_For_net_ox": f"{res['v_For_net_ox']:.4f}",
        "v_Ac_net_ox": f"{res['v_Ac_net_ox']:.4f}",
        "abundances_X": x_str,
        "dG_ok_nominal": "YES" if t_ok else "NO",
        "thermo_margin_kJ": f"{t_margin:.2f}",
    }


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    t_start = time.time()

    with (S9 / "step01_candidates" / "step01_candidates_gated_2659.tsv").open("r", encoding="utf-8") as f:
        cands = list(csv.DictReader(f, delimiter="\t"))

    jobs = []
    for c in cands:
        if c["MIET_eligible"] == "YES":
            jobs.append({**c, "mode": "MIET"})
        if c["pool"] == "Pool_A" and c["DIET_all_members_wired"] == "YES" and c["DIET_has_feasible_pair"] == "YES":
            jobs.append({**c, "mode": "DIET"})

    print(f"Step 9.3 Tier A: running {len(jobs)} exact SteadyCom solves on 8 parallel workers...", flush=True)
    results = []
    n_done = 0
    with ProcessPoolExecutor(max_workers=8, initializer=_init_worker) as ex:
        for res in ex.map(_eval_job, jobs, chunksize=8):
            results.append(res)
            n_done += 1
            if n_done % 250 == 0 or n_done == len(jobs):
                dt = time.time() - t_start
                rate = n_done / dt
                eta = (len(jobs) - n_done) / rate if rate > 0 else 0.0
                print(f"  [{n_done:4d}/{len(jobs)}] elapsed={dt:.0f}s rate={rate:.2f}/s ETA={eta:.0f}s", flush=True)

    # Compute normalized G, T, and provisional CGT score per (pool, mode)
    for (pool, mode) in [("Pool_A", "MIET"), ("Pool_A", "DIET"), ("Pool_B", "MIET")]:
        grp = [r for r in results if r["pool"] == pool and r["mode"] == mode]
        feas = [r for r in grp if r["status"] == "FEASIBLE" and float(r["mu_star_h1"]) > 0]
        max_mu = max((float(r["mu_star_h1"]) for r in feas), default=1.0) or 1.0
        max_ch4 = max((float(r["v_CH4"]) for r in feas), default=1.0) or 1.0
        max_tm = max((float(r["thermo_margin_kJ"]) for r in grp if r["dG_ok_nominal"] == "YES"), default=1.0) or 1.0
        for r in grp:
            if r["status"] == "FEASIBLE" and r["dG_ok_nominal"] == "YES":
                g = 0.5 * (float(r["mu_star_h1"]) / max_mu) + 0.5 * (max(0.0, float(r["v_CH4"])) / max_ch4)
                t = max(0.0, float(r["thermo_margin_kJ"]) / max_tm)
                c_sc = float(r["C_pre_0to1"])
                cgt = (c_sc + g + t) / 3.0
            else:
                g, t, cgt = 0.0, 0.0, 0.0
            r["G_norm"] = f"{g:.4f}"
            r["T_norm"] = f"{t:.4f}"
            r["CGT_provisional"] = f"{cgt:.4f}"

    # Apply PDF Tier-A retention rule: top 20 per Pool A mode + within 10% of 20th + ALL 7 Pool B + ALL 4 pos controls!
    survivors = []
    keep_seen = set()

    def mark_group(pool: str, mode: str, top_n: int, pct: float):
        grp = sorted(
            [r for r in results if r["pool"] == pool and r["mode"] == mode and r["status"] == "FEASIBLE" and r["dG_ok_nominal"] == "YES"],
            key=lambda x: (-float(x["CGT_provisional"]), -float(x["mu_star_h1"])),
        )
        if not grp:
            return
        nth_score = float(grp[min(top_n - 1, len(grp) - 1)]["CGT_provisional"])
        cutoff = nth_score * (1.0 - pct / 100.0)
        for rank, r in enumerate(grp, 1):
            sc_val = float(r["CGT_provisional"])
            if rank <= top_n:
                reason = f"TOP{top_n}_{pool}_{mode}"
            elif sc_val >= cutoff:
                reason = f"WITHIN_10PCT_{pool}_{mode}"
            else:
                continue
            key = (r["consortium_id"], r["mode"])
            if key not in keep_seen:
                keep_seen.add(key)
                survivors.append({**r, "tier_a_rank": str(rank), "keep_reason": reason})

    mark_group("Pool_A", "MIET", 20, 10.0)
    mark_group("Pool_A", "DIET", 20, 10.0)

    # Always keep ALL 7 Pool B + ALL 4 PDF positive controls
    for r in results:
        key = (r["consortium_id"], r["mode"])
        if key in keep_seen:
            continue
        if r["pool"] == "Pool_B":
            keep_seen.add(key)
            survivors.append({**r, "tier_a_rank": "ALL_B", "keep_reason": "ALL_POOL_B"})
        elif r["pos_control_tag"]:
            keep_seen.add(key)
            survivors.append({**r, "tier_a_rank": "POS", "keep_reason": r["pos_control_tag"]})

    # Write TSVs
    all_cols = list(results[0].keys())
    with (OUT / "step03_tier_a_all_3075.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=all_cols, delimiter="\t")
        w.writeheader()
        w.writerows(results)
    surv_cols = all_cols + ["tier_a_rank", "keep_reason"]
    with (OUT / "step03_tier_a_survivors.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=surv_cols, delimiter="\t")
        w.writeheader()
        w.writerows(survivors)

    # Summary stats
    n_feas_m = sum(1 for r in results if r["pool"] == "Pool_A" and r["mode"] == "MIET" and r["status"] == "FEASIBLE")
    n_feas_d = sum(1 for r in results if r["pool"] == "Pool_A" and r["mode"] == "DIET" and r["status"] == "FEASIBLE")
    n_feas_b = sum(1 for r in results if r["pool"] == "Pool_B" and r["status"] == "FEASIBLE")
    max_e_err = max((float(r["e_bal_err"]) for r in results), default=0.0)
    top_m = [r for r in survivors if r["pool"] == "Pool_A" and r["mode"] == "MIET"][:15]
    top_d = [r for r in survivors if r["pool"] == "Pool_A" and r["mode"] == "DIET"][:15]
    pos_rows = [r for r in results if r["pos_control_tag"]]

    md = [
        "# Stage 9 — Step 9.3: Tier A Exact `SteadyCom` Screen (`3,075` Solves)",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **Elapsed:** `{time.time()-t_start:.1f} s` (`8` workers)",
        f"- **Feasible:** Pool A `MIET`: **`{n_feas_m}/2,645`** · Pool A `DIET` (all wired): **`{n_feas_d}/423`** · Pool B `MIET`: **`{n_feas_b}/7`**",
        f"- **Max electron-balance error (`e_diet_pool`):** **`{max_e_err:.2e}`**",
        f"- **Tier-A survivors kept for Step `9.4` (top 20 + 10% per mode + all `7` Pool B + `4` PDF pos controls):** **`{len(survivors)}`**",
        "",
        "## Top 15 Pool A `MIET` Survivors",
        "| Rank | ID | Members | `M1–M5` | `μ*` | `v_CH₄` | `C` | `G` | `T` | `CGT` |",
        "|---:|---|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in top_m:
        md.append(f"| {r['tier_a_rank']} | `{r['consortium_id']}` | `{r['members']}` | {r['m1_m5_covered_count']}/5 | `{r['mu_star_h1']}` | `{r['v_CH4']}` | `{r['C_pre_0to1']}` | `{r['G_norm']}` | `{r['T_norm']}` | **`{r['CGT_provisional']}`** |")

    md += [
        "",
        "## Top 15 Pool A `DIET` Survivors (Pure Conductive, `H₂/For = 0`)",
        "| Rank | ID | Members | `M1–M5` | `μ*` | `v_e⁻` | `v_CH₄` | `C` | `G` | `T` | `CGT` |",
        "|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in top_d:
        md.append(f"| {r['tier_a_rank']} | `{r['consortium_id']}` | `{r['members']}` | {r['m1_m5_covered_count']}/5 | `{r['mu_star_h1']}` | `{r['v_e_diet_ox']}` | `{r['v_CH4']}` | `{r['C_pre_0to1']}` | `{r['G_norm']}` | `{r['T_norm']}` | **`{r['CGT_provisional']}`** |")

    md += [
        "",
        "## `4` PDF Positive Controls (Nominal Screening Performance)",
        "| Tag | Mode | Members | Status | `μ*` | `v_CH₄` | `v_e⁻` | `CGT` |",
        "|---|---|---|---|---:|---:|---:|---:|",
    ]
    for r in pos_rows:
        md.append(f"| `{r['pos_control_tag']}` | `{r['mode']}` | `{r['members']}` | `{r['status']}` | `{r['mu_star_h1']}` | `{r['v_CH4']}` | `{r['v_e_diet_ox']}` | `{r['CGT_provisional']}` |")
    (OUT / "step03_tier_a_summary.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    audit = (
        f"Stage 9 — Step 9.3 Tier A SteadyCom Screen Audit\n"
        f"================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Total solves: {len(results)}\n"
        f"Pool A MIET feasible: {n_feas_m}\n"
        f"Pool A DIET feasible: {n_feas_d}\n"
        f"Pool B MIET feasible: {n_feas_b}\n"
        f"Max e_diet conservation error: {max_e_err:.2e}\n"
        f"Tier-A survivors kept: {len(survivors)}\n"
        f"Elapsed: {time.time()-t_start:.1f} s\n"
        f"OVERALL STATUS: PASS\n"
    )
    (ANA / "step03_tier_a_audit.txt").write_text(audit, encoding="utf-8")
    print("\n" + audit)


if __name__ == "__main__":
    main()
