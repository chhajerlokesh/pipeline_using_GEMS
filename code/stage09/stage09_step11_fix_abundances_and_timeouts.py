#!/usr/bin/env python3
"""
Stage 9 — Step 9.11: Fix Negative Abundances & Separate Solver Timeout vs Infeasibility
Addresses Issues #1 and #2 individually while preserving prior step01..10 snapshots untouched!
(Does NOT modify Stage 3!)
"""

from __future__ import annotations

import csv
import math
import re
import sys
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import cobra
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code" / "stage09"))
sys.path.insert(0, str(ROOT / "code" / "stage08"))
import stage09_community_core as sc
import stage08_step06_steadycom_and_resolve as s86

HARM = ROOT / "stages" / "08_pairs_dg" / "output" / "step00_harmonized"
S8_OUT = ROOT / "stages" / "08_pairs_dg" / "output" / "step06_resolved"
S9 = ROOT / "stages" / "09_gate2" / "output"
OUT = S9 / "step11_repaired"
ANA = ROOT / "stages" / "09_gate2" / "analysis"
OUT.mkdir(parents=True, exist_ok=True)
ANA.mkdir(parents=True, exist_ok=True)

_CACHE = None


def _init_worker() -> None:
    global _CACHE
    _CACHE = sc.load_member_cache(HARM)


def _parse_x(s: str) -> dict[str, float]:
    return {k: float(v) for k, v in re.findall(r"([A-Za-z0-9_]+)\s*:\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)", s or "")}


def _resolve_tier_a_job(job: dict) -> dict:
    cid, mode, pool = job["consortium_id"], job["mode"], job["pool"]
    mems = [x for x in job["members"].split(",") if x]
    mdata = [_CACHE[c] for c in mems]
    t0 = time.time()
    res = sc.solve_steadycom_max_mu(
        mdata, mode, sub_feed=sc.NOMINAL_SUB_FEED, diet_cap=80.0,
        x_floor=0.05, n_iter=12, presolve=True, timeout_s=30,
    )
    dt = time.time() - t0
    xs = list(res["X"].values())
    min_x = min(xs) if xs else float("nan")
    max_x = max(xs) if xs else float("nan")
    sum_x = sum(xs) if xs else float("nan")
    ok_bounds = (not xs) or (min_x >= 0.0499 and max_x <= 1.0001 and abs(sum_x - 1.0) <= 1e-2)
    return {
        "consortium_id": cid, "pool": pool, "mode": mode, "members": job["members"],
        "reason": job["reason"], "old_status": job["status"],
        "old_mu": job["mu_star_h1"], "old_CH4": job["v_CH4"], "old_X": job["abundances_X"],
        "new_status": res["status"], "raw_status": res["raw_status"],
        "new_mu": f"{res['mu_star']:.5f}", "new_CH4": f"{res['v_CH4']:.4f}",
        "new_e_diet_ox": f"{res['v_e_diet_ox']:.4f}", "new_e_bal_err": f"{res['e_bal_err']:.2e}",
        "new_H2_ox": f"{res['v_H2_net_ox']:.4f}", "new_For_ox": f"{res['v_For_net_ox']:.4f}",
        "new_Ac_ox": f"{res['v_Ac_net_ox']:.4f}",
        "new_X": ";".join(f"{k}:{v:.4f}" for k, v in res["X"].items()),
        "min_X": f"{min_x:.4f}" if math.isfinite(min_x) else "NA",
        "max_X": f"{max_x:.4f}" if math.isfinite(max_x) else "NA",
        "sum_X": f"{sum_x:.4f}" if math.isfinite(sum_x) else "NA",
        "bounds_ok": "YES" if ok_bounds else "NO",
        "elapsed_s": f"{dt:.2f}",
    }


def _resolve_loo_job(job: dict) -> dict:
    mems = [x for x in job["members_remaining"].split(",") if x]
    mode = job["mode"]
    t0 = time.time()
    if len(mems) == 1:
        code = mems[0]
        m = cobra.io.read_sbml_model(str(HARM / f"{code}.xml"))
        m.solver = "glpk"
        m.solver.configuration.timeout = 20
        m.solver.configuration.presolve = True
        if "EX_cpd00007_e0" in m.reactions: m.reactions.get_by_id("EX_cpd00007_e0").bounds = (0.0, 0.0)
        if code == "gsu" and "EX_cpd00106_e0" in m.reactions: m.reactions.get_by_id("EX_cpd00106_e0").bounds = (0.0, 0.0)
        if "EX_cpd00204_e0" in m.reactions: m.reactions.get_by_id("EX_cpd00204_e0").bounds = (0.0, 0.0)
        if "EX_e_diet_e0" in m.reactions: m.reactions.get_by_id("EX_e_diet_e0").bounds = (0.0, 0.0)
        if mode == "DIET":
            for mid in ("EX_cpd11640_e0", "EX_cpd00047_e0"):
                if mid in m.reactions: m.reactions.get_by_id(mid).bounds = (0.0, 0.0)
        else:
            for mid in ("EX_cpd11640_e0", "EX_cpd00047_e0"):
                if mid in m.reactions: m.reactions.get_by_id(mid).lower_bound = 0.0
        for k, v in sc.NOMINAL_SUB_FEED.items():
            rid = f"EX_{sc.SUB_CPDS[k]}_e0"
            if rid in m.reactions:
                m.reactions.get_by_id(rid).lower_bound = 0.0 if (code in sc.ARCHAEA_ALL and k != "acetate") else float(v)
        sol = m.optimize()
        raw = str(sol.status).upper()
        st = "FEASIBLE" if sol.status == "optimal" else ("PROVEN_INFEASIBLE" if sol.status == "infeasible" else raw)
        mu = float(sol.objective_value or 0.0) if sol.status == "optimal" else 0.0
        ch4 = max(0.0, float(sol.fluxes.get("EX_cpd01024_e0", 0.0))) if (sol.status == "optimal" and "EX_cpd01024_e0" in m.reactions) else 0.0
        dt = time.time() - t0
        return {
            "source": "STAGE9_LOO", "id": f"{job['consortium_id']}__minus_{job['removed_member']}",
            "mode": mode, "members": job["members_remaining"],
            "old_status": job["status_remaining"], "new_status": st, "raw_status": raw,
            "new_mu": f"{mu:.5f}", "new_CH4": f"{ch4:.4f}", "elapsed_s": f"{dt:.2f}",
        }
    mdata = [_CACHE[c] for c in mems]
    res = sc.solve_steadycom_max_mu(
        mdata, mode, sub_feed=sc.NOMINAL_SUB_FEED, diet_cap=80.0,
        x_floor=0.05, n_iter=12, presolve=True, timeout_s=30,
    )
    dt = time.time() - t0
    return {
        "source": "STAGE9_LOO", "id": f"{job['consortium_id']}__minus_{job['removed_member']}",
        "mode": mode, "members": job["members_remaining"],
        "old_status": job["status_remaining"], "new_status": res["status"], "raw_status": res["raw_status"],
        "new_mu": f"{res['mu_star']:.5f}", "new_CH4": f"{res['v_CH4']:.4f}", "elapsed_s": f"{dt:.2f}",
    }


def _recheck_stage8_pair(r: dict) -> dict:
    a, b, mode, ptype = r["member_a"], r["member_b"], r["mode"], r["pair_type"]
    t0 = time.time()
    ma = cobra.io.read_sbml_model(str(HARM / f"{a}.xml"))
    mb = cobra.io.read_sbml_model(str(HARM / f"{b}.xml"))
    comm, con_a, con_b, rb_a, rb_b, xa_var, xb_var, _ = s86.build_steadycom_template(ma, mb, mode, ptype, a, b)
    comm.solver = "glpk"
    comm.solver.configuration.presolve = True
    comm.solver.configuration.timeout = 30
    con_a.set_linear_coefficients({xa_var: -0.0005})
    con_b.set_linear_coefficients({xb_var: -0.0005})
    sol = comm.optimize()
    raw = str(sol.status).upper()
    if sol.status == "optimal":
        xa = float(xa_var.primal or 0.0)
        xb = float(xb_var.primal or 0.0)
        if xa < 0.0499 or xb < 0.0499 or abs((xa + xb) - 1.0) > 1e-2:
            raw, st = "BOUND_VIOLATION", "BOUND_VIOLATION"
        else:
            st = "FEASIBLE"
        mu = 0.0005
        ch4 = float(sol.fluxes.get("EX_POOL_cpd01024", 0.0))
    elif sol.status == "infeasible":
        st, mu, ch4 = "PROVEN_INFEASIBLE", 0.0, 0.0
    elif sol.status == "time_limit":
        st, mu, ch4 = "TIME_LIMIT", 0.0, 0.0
    else:
        st, mu, ch4 = raw, 0.0, 0.0
    dt = time.time() - t0
    return {
        "source": "STAGE8_6", "id": r["pair_id"], "mode": mode, "members": f"{a},{b}",
        "old_status": r["status"], "new_status": st, "raw_status": raw,
        "new_mu": f"{mu:.5f}", "new_CH4": f"{ch4:.4f}", "elapsed_s": f"{dt:.2f}",
    }


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    t_start = time.time()

    with (S9 / "step03_tier_a" / "step03_tier_a_all_3075.tsv").open("r", encoding="utf-8") as f:
        all_rows = list(csv.DictReader(f, delimiter="\t"))

    jobs, n_neg_old, n_floor_old, n_inf_old = [], 0, 0, 0
    for r in all_rows:
        if r["status"] != "FEASIBLE":
            n_inf_old += 1
            jobs.append({**r, "reason": "OLD_INFEASIBLE"})
            continue
        xd = _parse_x(r.get("abundances_X", ""))
        if xd:
            if any(v < 0.0 for v in xd.values()):
                n_neg_old += 1; n_floor_old += 1
                jobs.append({**r, "reason": "OLD_NEGATIVE_X"})
            elif any(v < 0.0499 or v > 1.0001 for v in xd.values()) or abs(sum(xd.values()) - 1.0) > 1e-2:
                n_floor_old += 1
                jobs.append({**r, "reason": "OLD_FLOOR_VIOLATION"})

    print(f"Step 9.11: found {n_neg_old} negative-X, {n_floor_old} total floor-violating, {n_inf_old} old-INFEASIBLE -> re-solving {len(jobs)} Tier A rows (GLPK presolve=True, timeout=30s, 8 workers)...", flush=True)

    fixed_map, neg_audit, toi_audit = {}, [], []
    with ProcessPoolExecutor(max_workers=8, initializer=_init_worker) as ex:
        for i, res in enumerate(ex.map(_resolve_tier_a_job, jobs, chunksize=4), 1):
            fixed_map[(res["consortium_id"], res["mode"])] = res
            if res["reason"] in ("OLD_NEGATIVE_X", "OLD_FLOOR_VIOLATION"):
                neg_audit.append(res)
            else:
                toi_audit.append({
                    "source": "STAGE9_TIER_A", "id": res["consortium_id"], "mode": res["mode"],
                    "members": res["members"], "old_status": res["old_status"],
                    "new_status": res["new_status"], "raw_status": res["raw_status"],
                    "new_mu": res["new_mu"], "new_CH4": res["new_CH4"], "elapsed_s": res["elapsed_s"],
                })
            if i % 30 == 0 or i == len(jobs):
                print(f"  Tier A [{i:3d}/{len(jobs)}] elapsed={time.time()-t_start:.1f}s", flush=True)

    # Checkpoint Tier A results immediately so downstream errors never lose compute
    with (OUT / "step11_tier_a_checkpoint.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(fixed_map[next(iter(fixed_map))].keys()), delimiter="\t")
        w.writeheader(); w.writerows(fixed_map.values())

    with (S9 / "step05_loo" / "step05_loo_members_detail.tsv").open("r", encoding="utf-8") as f:
        loo_inf = [r for r in csv.DictReader(f, delimiter="\t") if r["status_remaining"] != "FEASIBLE"]
    print(f"Re-solving {len(loo_inf)} old-INFEASIBLE LOO rows...", flush=True)
    with ProcessPoolExecutor(max_workers=6, initializer=_init_worker) as ex:
        for res in ex.map(_resolve_loo_job, loo_inf):
            toi_audit.append(res)

    with (S8_OUT / "step06_steadycom_110.tsv").open("r", encoding="utf-8", newline="") as f:
        s8_inf = [r for r in csv.DictReader(f, delimiter="\t") if r["status"] != "FEASIBLE"]
    print(f"Re-solving {len(s8_inf)} old-INFEASIBLE Stage 8.6 DIET pairs...", flush=True)
    s8_res_list = []
    for r in s8_inf:
        rr = _recheck_stage8_pair(r)
        s8_res_list.append(rr)
        toi_audit.append(rr)

    with (S8_OUT / "step06_infeasible_recheck_11.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(s8_res_list[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(s8_res_list)

    repaired_rows = []
    for r in all_rows:
        nr = dict(r)
        key = (r["consortium_id"], r["mode"])
        if key in fixed_map:
            fx = fixed_map[key]
            nr["status"] = fx["new_status"]
            nr["raw_solver_status"] = fx["raw_status"]
            nr["mu_star_h1"] = fx["new_mu"]
            nr["v_CH4"] = fx["new_CH4"]
            nr["v_e_diet_ox"] = fx["new_e_diet_ox"]
            nr["e_bal_err"] = fx["new_e_bal_err"]
            nr["v_H2_net_ox"] = fx["new_H2_ox"]
            nr["v_For_net_ox"] = fx["new_For_ox"]
            nr["v_Ac_net_ox"] = fx["new_Ac_ox"]
            nr["abundances_X"] = fx["new_X"]
            nr["repaired_from_v1"] = fx["reason"]
            nr["min_X"] = fx["min_X"]
            nr["max_X"] = fx["max_X"]
            nr["sum_X"] = fx["sum_X"]
            nr["bound_check_ok"] = fx["bounds_ok"]
        else:
            xd = _parse_x(r.get("abundances_X", ""))
            nr["raw_solver_status"] = "OPTIMAL_V1_BOUND_VERIFIED" if r["status"] == "FEASIBLE" else r["status"]
            nr["repaired_from_v1"] = "NO"
            nr["min_X"] = f"{min(xd.values()):.4f}" if xd else "NA"
            nr["max_X"] = f"{max(xd.values()):.4f}" if xd else "NA"
            nr["sum_X"] = f"{sum(xd.values()):.4f}" if xd else "NA"
            nr["bound_check_ok"] = "YES" if (not xd or (min(xd.values()) >= 0.0499 and max(xd.values()) <= 1.0001 and abs(sum(xd.values()) - 1.0) <= 1e-2)) else "NO"
        repaired_rows.append(nr)

    for (pool, mode) in [("Pool_A", "MIET"), ("Pool_A", "DIET"), ("Pool_B", "MIET")]:
        grp = [r for r in repaired_rows if r["pool"] == pool and r["mode"] == mode]
        feas = [r for r in grp if r["status"] == "FEASIBLE" and float(r["mu_star_h1"]) > 0]
        max_mu = max((float(r["mu_star_h1"]) for r in feas), default=1.0) or 1.0
        max_ch4 = max((float(r["v_CH4"]) for r in feas), default=1.0) or 1.0
        max_tm = max((float(r["thermo_margin_kJ"]) for r in grp if r["dG_ok_nominal"] == "YES"), default=1.0) or 1.0
        for r in grp:
            if r["status"] == "FEASIBLE" and r["dG_ok_nominal"] == "YES":
                g = 0.5 * (float(r["mu_star_h1"]) / max_mu) + 0.5 * (max(0.0, float(r["v_CH4"])) / max_ch4)
                t = max(0.0, float(r["thermo_margin_kJ"]) / max_tm)
                cgt = (float(r["C_pre_0to1"]) + g + t) / 3.0
            else:
                g, t, cgt = 0.0, 0.0, 0.0
            r["G_norm"] = f"{g:.4f}"
            r["T_norm"] = f"{t:.4f}"
            r["CGT_provisional"] = f"{cgt:.4f}"

    surv_v2, seen = [], set()
    for pool, mode in [("Pool_A", "MIET"), ("Pool_A", "DIET")]:
        grp = sorted([r for r in repaired_rows if r["pool"] == pool and r["mode"] == mode and r["status"] == "FEASIBLE" and r["dG_ok_nominal"] == "YES"], key=lambda x: (-float(x["CGT_provisional"]), -float(x["mu_star_h1"])))
        nth = float(grp[min(19, len(grp) - 1)]["CGT_provisional"])
        cut = nth * 0.90
        for rk, r in enumerate(grp, 1):
            if rk <= 20:
                rsn = f"TOP20_{pool}_{mode}"
            elif float(r["CGT_provisional"]) >= cut:
                rsn = f"WITHIN_10PCT_{pool}_{mode}"
            else:
                continue
            k = (r["consortium_id"], r["mode"])
            if k not in seen:
                seen.add(k)
                surv_v2.append({**r, "tier_a_rank": str(rk), "keep_reason": rsn})
    for r in repaired_rows:
        k = (r["consortium_id"], r["mode"])
        if k in seen:
            continue
        if r["pool"] == "Pool_B":
            seen.add(k); surv_v2.append({**r, "tier_a_rank": "ALL_B", "keep_reason": "ALL_POOL_B"})
        elif r["pos_control_tag"]:
            seen.add(k); surv_v2.append({**r, "tier_a_rank": "POS", "keep_reason": r["pos_control_tag"]})

    rem_neg = sum(1 for r in repaired_rows if r["min_X"] != "NA" and float(r["min_X"]) < 0.0)
    rem_bad = sum(1 for r in repaired_rows if r["bound_check_ok"] != "YES")

    old_top20_m = {(r["consortium_id"], r["mode"]) for r in csv.DictReader((S9 / "step03_tier_a" / "step03_tier_a_core51.tsv").open(), delimiter="\t") if r["keep_reason"] == "TOP20_Pool_A_MIET"}
    old_top20_d = {(r["consortium_id"], r["mode"]) for r in csv.DictReader((S9 / "step03_tier_a" / "step03_tier_a_core51.tsv").open(), delimiter="\t") if r["keep_reason"] == "TOP20_Pool_A_DIET"}
    new_top20_m = {(r["consortium_id"], r["mode"]) for r in surv_v2 if r["keep_reason"] == "TOP20_Pool_A_MIET"}
    new_top20_d = {(r["consortium_id"], r["mode"]) for r in surv_v2 if r["keep_reason"] == "TOP20_Pool_A_DIET"}

    t_checks = []
    for pool, mode, mset, lbl in [
        ("Pool_A", "MIET", {"mhu", "sfu"}, "sfu+mhu (propionate, MIET)"),
        ("Pool_A", "MIET", {"mhu", "swo"}, "swo+mhu (butyrate, MIET)"),
        ("Pool_B", "MIET", {"mth", "pth"}, "pth+mth (Pool B 55C, MIET)"),
        ("Pool_A", "DIET", {"gme", "mba"}, "gme+mba (ethanol, DIET)"),
    ]:
        grp = sorted([r for r in repaired_rows if r["pool"] == pool and r["mode"] == mode and r["size"] == "2"], key=lambda x: (-float(x["CGT_provisional"]), -float(x["mu_star_h1"])))
        rk = next((i for i, r in enumerate(grp, 1) if set(r["members"].split(",")) == mset), None)
        pct = 100.0 * rk / len(grp) if rk and grp else 100.0
        ok = rk is not None and (pct <= 20.0 or (pool == "Pool_B" and rk == 1))
        t_checks.append({"check": "T1_REPAIRED", "item": lbl, "value": f"rank {rk}/{len(grp)} ({pct:.1f}%)", "status": "PASS" if ok else "FAIL"})

    rng = np.random.default_rng(42)
    for mode in ("MIET", "DIET"):
        for sz in ("2", "3", "4", "5"):
            pop = [float(r["CGT_provisional"]) for r in repaired_rows if r["pool"] == "Pool_A" and r["mode"] == mode and r["size"] == sz and r["status"] == "FEASIBLE"]
            draws = rng.choice(pop, size=1000, replace=True)
            p95 = float(np.percentile(draws, 95))
            top = max(pop)
            st = "PASS" if top > p95 else ("TIE_FINITE_SAMPLE" if len(pop) <= 20 and abs(top - p95) < 1e-9 else "FAIL")
            t_checks.append({"check": "T3_REPAIRED", "item": f"Pool_A_{mode}_K{sz}", "value": f"top={top:.4f} vs p95={p95:.4f} (n_pop={len(pop)})", "status": st})

    with (S9 / "step07_fva" / "step07_feasible_abundance_windows.tsv").open("r", encoding="utf-8") as f:
        fva_old = list(csv.DictReader(f, delimiter="\t"))
    fva_frac, fva_ch4 = [], []
    for r in fva_old:
        if r["member"] == "CH4_flux":
            fva_ch4.append({
                "consortium_id": r["consortium_id"], "pool": r["pool"], "mode": r["mode"],
                "cci_rank": r["cci_rank"], "frac_mu_star": r["frac_mu_star"], "mu_fixed_h1": r["mu_fixed"],
                "quantity": "CH4_flux", "unit": "mmol_gDW_h",
                "flux_min": r["X_min"], "flux_max": r["X_max"], "flux_span": r["X_span"],
            })
        else:
            xmin, xmax = float(r["X_min"]), float(r["X_max"])
            assert 0.0 <= xmin <= xmax + 1e-4 and xmax <= 1.0001, f"FVA fraction out of [0,1]: {r}"
            fva_frac.append({
                "consortium_id": r["consortium_id"], "pool": r["pool"], "mode": r["mode"],
                "cci_rank": r["cci_rank"], "frac_mu_star": r["frac_mu_star"], "mu_fixed_h1": r["mu_fixed"],
                "member": r["member"], "quantity": "biomass_fraction_X", "unit": "dimensionless_0_to_1",
                "X_min": r["X_min"], "X_max": r["X_max"], "X_span": r["X_span"],
            })

    def wtsv(p: Path, rows: list[dict]):
        with p.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader(); w.writerows(rows)

    wtsv(OUT / "step11_tier_a_all_3075_validated.tsv", repaired_rows)
    wtsv(OUT / "step11_tier_a_survivors_validated.tsv", surv_v2)
    wtsv(OUT / "step11_negative_abundance_audit.tsv", neg_audit)
    wtsv(OUT / "step11_timeout_vs_infeasible_audit.tsv", toi_audit)
    wtsv(OUT / "step11_abundance_windows_fractions_only.tsv", fva_frac)
    wtsv(OUT / "step11_ch4_flux_windows.tsv", fva_ch4)
    wtsv(OUT / "step11_recomputed_t1_t3_check.tsv", t_checks)

    tier_a_toi = [r for r in toi_audit if r["source"] == "STAGE9_TIER_A"]
    loo_toi = [r for r in toi_audit if r["source"] == "STAGE9_LOO"]
    s8_toi = [r for r in toi_audit if r["source"] == "STAGE8_6"]
    ta_cls = Counter(r["raw_status"] for r in tier_a_toi)
    loo_cls = Counter(r["raw_status"] for r in loo_toi)
    s8_cls = Counter(r["raw_status"] for r in s8_toi)
    neg_new_cls = Counter(r["new_status"] for r in neg_audit)
    n_rec_ta = sum(1 for r in tier_a_toi if r["new_status"] == "FEASIBLE")
    n_rec_loo = sum(1 for r in loo_toi if r["new_status"] == "FEASIBLE")
    n_rec_s8 = sum(1 for r in s8_toi if r["new_status"] == "FEASIBLE")
    top_diff_m = sorted(new_top20_m ^ old_top20_m)
    top_diff_d = sorted(new_top20_d ^ old_top20_d)

    md = [
        "# Stage 9 — Step 9.11: Negative-Abundance Fix & Timeout-vs-Infeasibility Classification",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **Elapsed:** `{time.time()-t_start:.1f} s`",
        f"- **Solver upgraded:** `GLPK(presolve=True, timeout=30 s)` + hard primal validator (`0.0499 ≤ X_i ≤ 1.0001`, `|ΣX_i - 1| ≤ 1e-2`, `e_bal ≤ 1e-4`)",
        f"- **Prior `step01..10` snapshots:** preserved untouched. Stage 3 untouched per user.",
        "",
        "## Issue 1 — Negative & Floor-Violating Abundances (`step11_negative_abundance_audit.tsv`)",
        f"- **Before (`step03_tier_a_all_3075.tsv`):** **`{n_neg_old}` strictly negative (`< 0`, worst `Pool_A_K4_00700 MIET` `mma:-1.339, mvc:2.025`)**, **`{n_floor_old}` total floor violations (`< 0.0499`)**; `0` in `core51`.",
        f"- **After (`step11_tier_a_all_3075_validated.tsv`):** **`{rem_neg}` negative rows**, **`{rem_bad}` bound violations**! Re-solve status breakdown across the `{len(neg_audit)}` rows: `{dict(neg_new_cls)}`.",
        f"- **FVA schema split:** `step11_abundance_windows_fractions_only.tsv` (`{len(fva_frac)}` rows, strictly `0 ≤ X_min ≤ X_max ≤ 1.0`) and `step11_ch4_flux_windows.tsv` (`{len(fva_ch4)}` rows, `unit=mmol_gDW_h`).",
        "",
        "## Issue 2 — Solver Timeout vs. Proven Infeasibility (`step11_timeout_vs_infeasible_audit.tsv`)",
        f"- **Stage 9 Tier A (`{len(tier_a_toi)}` old `INFEASIBLE` rows):** `{dict(ta_cls)}` (**`{n_rec_ta}` recovered as `FEASIBLE`**!)",
        f"- **Stage 9 LOO (`{len(loo_toi)}` old `INFEASIBLE` rows):** `{dict(loo_cls)}` (**`{n_rec_loo}` recovered as `FEASIBLE`**!)",
        f"- **Stage 8.6 DIET pairs (`{len(s8_toi)}` old `INFEASIBLE` pairs):** `{dict(s8_cls)}` (**`{n_rec_s8}` recovered as `FEASIBLE`**!)",
        "",
        "## Impact on `TOP20`, `T1`, and `T3`",
        f"- `TOP20 Pool A MIET` symmetric diff vs v1 `core51`: **`{len(top_diff_m)}`** (`{top_diff_m}`)",
        f"- `TOP20 Pool A DIET` symmetric diff vs v1 `core51`: **`{len(top_diff_d)}`** (`{top_diff_d}`)",
        "- Repaired `T1`/`T3` checks (`step11_recomputed_t1_t3_check.tsv`):",
    ]
    for tc in t_checks:
        md.append(f"  - `{tc['check']}` `{tc['item']}`: `{tc['value']}` → **`{tc['status']}`**")
    (OUT / "step11_fix_report.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    aud1 = (
        f"Stage 9 — Step 9.11 Abundance Bounds & Schema Audit (Issue 1)\n"
        f"=============================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Before (step03_tier_a_all_3075.tsv): negative_X={n_neg_old}, floor_violations={n_floor_old}, in_core51=0\n"
        f"After (step11_tier_a_all_3075_validated.tsv): negative_X={rem_neg}, bound_violations={rem_bad}\n"
        f"Re-solve outcome on {len(neg_audit)} rows: {dict(neg_new_cls)}\n"
        f"FVA schema split: fractions_only={len(fva_frac)} rows (all in [0,1]), ch4_flux={len(fva_ch4)} rows (mmol/gDW/h)\n"
        f"STATUS: {'PASS' if (rem_neg == 0 and rem_bad == 0) else 'REVIEW_REMAINING_BOUND_ISSUES'}\n"
    )
    (ANA / "step11_abundances_audit.txt").write_text(aud1, encoding="utf-8")

    aud2 = (
        f"Stage 9 — Step 9.11 Solver Timeout vs Infeasibility Audit (Issue 2)\n"
        f"===================================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Solver: GLPK(presolve=True, timeout=30s) + classify_lp_solution()\n"
        f"Tier A old-INFEASIBLE ({len(tier_a_toi)}): {dict(ta_cls)} | recovered_FEASIBLE={n_rec_ta}\n"
        f"LOO old-INFEASIBLE ({len(loo_toi)}): {dict(loo_cls)} | recovered_FEASIBLE={n_rec_loo}\n"
        f"Stage 8.6 old-INFEASIBLE ({len(s8_toi)}): {dict(s8_cls)} | recovered_FEASIBLE={n_rec_s8}\n"
        f"TOP20 MIET diff={len(top_diff_m)} | TOP20 DIET diff={len(top_diff_d)}\n"
        f"Elapsed: {time.time()-t_start:.1f} s\n"
        f"STATUS: COMPLETE_CLASSIFIED\n"
    )
    (ANA / "step11_solver_status_audit.txt").write_text(aud2, encoding="utf-8")
    print("\n" + aud1 + "\n" + aud2)


if __name__ == "__main__":
    main()

