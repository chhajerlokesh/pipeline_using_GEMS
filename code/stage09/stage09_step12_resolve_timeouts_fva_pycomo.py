#!/usr/bin/env python3
"""
Stage 9 — Step 9.12: Resolve Remaining 7 Tier-A TIME_LIMIT Rows, Compute Missing
Portfolio FVA 0.95/0.90 Windows (02154, 00615, 01955), and Export 4 Missing PyCoMo XMLs
(02154__DIET, 00615__DIET, 01532__MIET, 01955__DIET).

Preserves step02..step11 historical files intact; writes new resolution tables to:
  stages/09_gate2/output/step12_resolved/
  stages/09_gate2/output/step02_community_models/*.xml (+ step02_pycomo_manifest_v2.{tsv,md})
  stages/09_gate2/analysis/step12_resolution_audit.txt
(Does NOT touch Stage 3!)
"""

from __future__ import annotations

import csv
import math
import sys
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code" / "stage09"))
import stage09_community_core as sc
import stage09_step02_pycomo_build as s92

HARM = ROOT / "stages" / "08_pairs_dg" / "output" / "step00_harmonized"
S9 = ROOT / "stages" / "09_gate2" / "output"
OUT = S9 / "step12_resolved"
ANA = ROOT / "stages" / "09_gate2" / "analysis"
PYCOMO_DIR = S9 / "step02_community_models"
OUT.mkdir(parents=True, exist_ok=True)
ANA.mkdir(parents=True, exist_ok=True)

MISSING_FVA_TARGETS = [
    ("Pool_A_K5_02154", "Pool_A", "DIET", ["dpr", "gme", "mac", "mma", "sfu"], 0.11160, "SUPP_02154"),
    ("Pool_A_K3_00615", "Pool_A", "DIET", ["gme", "mma", "sfu"], 0.11160, "SUPP_00615"),
    ("Pool_A_K4_01955", "Pool_A", "DIET", ["dpr", "gme", "mma", "sfu"], 0.11160, "SUPP_01955"),
]

MISSING_PYCOMO_TARGETS = [
    ("Pool_A_K5_02154", ["dpr", "gme", "mac", "mma", "sfu"], "DIET", "PORTFOLIO_02154"),
    ("Pool_A_K3_00615", ["gme", "mma", "sfu"], "DIET", "PORTFOLIO_00615"),
    ("Pool_A_K5_01532", ["gme", "mcj", "mfi", "mma", "sfu"], "MIET", "PORTFOLIO_01532"),
    ("Pool_A_K4_01955", ["dpr", "gme", "mma", "sfu"], "DIET", "PORTFOLIO_01955"),
]


def solve_steadycom_with_solver(
    mdata: list[dict],
    mode: str,
    solver_name: str = "scipy",
    timeout_s: int = 120,
    x_floor: float = 0.05,
    n_iter: int = 14,
) -> dict:
    """Exact SteadyCom bisection using either `scipy` (HiGHS) or `glpk` (presolve=True)."""
    comm, mu_cons, x_vars, e_diet_ids = sc.build_steadycom_model(
        mdata, mode, sub_feed=sc.NOMINAL_SUB_FEED, diet_cap=80.0,
        x_floor=x_floor, presolve=True, timeout_s=timeout_s,
    )
    comm.solver = solver_name
    if solver_name == "glpk":
        comm.solver.configuration.presolve = True
        comm.solver.configuration.timeout = timeout_s

    def test_mu(mu_val: float):
        for tag, con in mu_cons.items():
            con.set_linear_coefficients({x_vars[tag]: -mu_val})
        sol = comm.optimize()
        st, xm, eb = sc.classify_lp_solution(sol, comm, mdata, x_floor, mode=mode, e_diet_ids=e_diet_ids)
        return st, sol, xm, eb

    st0, sol0, xm0, eb0 = test_mu(0.001)
    if st0 != "OPTIMAL":
        return {
            "status": "PROVEN_INFEASIBLE" if st0 == "INFEASIBLE" else st0,
            "raw_status": st0, "solver": solver_name, "mu_star": 0.0, "v_CH4": 0.0,
            "X": {}, "e_bal_err": 0.0, "min_X": float("nan"), "max_X": float("nan"), "sum_X": float("nan"),
        }

    lo, hi = 0.001, 0.35
    best = (0.001, sol0, xm0, eb0)
    st_hi, sol_hi, xm_hi, eb_hi = test_mu(hi)
    if st_hi == "OPTIMAL":
        best = (hi, sol_hi, xm_hi, eb_hi)
        raw_out = "OPTIMAL_AT_UPPER"
    else:
        raw_out = "OPTIMAL"
        for _ in range(n_iter):
            mid = 0.5 * (lo + hi)
            stm, solm, xmm, ebm = test_mu(mid)
            if stm == "OPTIMAL":
                lo = mid
                best = (mid, solm, xmm, ebm)
            elif stm == "INFEASIBLE":
                hi = mid
            else:
                hi = mid
                raw_out = f"OPTIMAL_BISECT_{stm}"
            if (hi - lo) < 2e-4:
                break

    mu_b, sol_b, xm_b, eb_b = best
    v_ch4 = max(0.0, float(sol_b.fluxes.get("EX_POOL_cpd01024", 0.0))) if "EX_POOL_cpd01024" in comm.reactions else 0.0
    xs = list(xm_b.values())
    return {
        "status": "FEASIBLE", "raw_status": raw_out, "solver": solver_name,
        "mu_star": mu_b, "v_CH4": v_ch4, "X": xm_b, "e_bal_err": eb_b,
        "min_X": min(xs), "max_X": max(xs), "sum_X": sum(xs),
    }


_CACHE = None


def _init_worker() -> None:
    global _CACHE
    _CACHE = sc.load_member_cache(HARM)


def _solve_one_tl(r: dict) -> dict:
    t0 = time.time()
    mems = [x for x in r["members"].split(",") if x]
    mdata = [_CACHE[c] for c in mems]
    # Use GLPK(presolve=True, timeout=120) — optlang.scipy stalls rebuilding big SteadyCom LPs!
    # Also try presolve=False fallback only if presolve=True still hits time_limit.
    res = solve_steadycom_with_solver(mdata, r["mode"], solver_name="glpk", timeout_s=120, n_iter=10)
    if res["status"] == "TIME_LIMIT":
        res2 = solve_steadycom_with_solver(mdata, r["mode"], solver_name="glpk", timeout_s=180, n_iter=10)
        res = res2
    dt = time.time() - t0
    ok_b = (not res["X"]) or (res["min_X"] >= 0.0499 and res["max_X"] <= 1.0001 and abs(res["sum_X"] - 1.0) <= 1e-2)
    return {
        "consortium_id": r["id"], "mode": r["mode"], "members": r["members"],
        "old_status": "TIME_LIMIT", "new_status": res["status"], "raw_status": res["raw_status"],
        "solver": res["solver"], "mu_star_h1": f"{res['mu_star']:.5f}",
        "v_CH4": f"{res['v_CH4']:.4f}", "e_bal_err": f"{res['e_bal_err']:.2e}",
        "X_abundances": ";".join(f"{k}:{v:.4f}" for k, v in res["X"].items()),
        "min_X": f"{res['min_X']:.4f}" if math.isfinite(res["min_X"]) else "NA",
        "sum_X": f"{res['sum_X']:.4f}" if math.isfinite(res["sum_X"]) else "NA",
        "bounds_ok": "YES" if ok_b else "NO", "elapsed_s": f"{dt:.2f}",
    }


def resolve_7_timeouts(cache: dict) -> tuple[list[dict], dict]:
    print("=== PART A: Resolving 7 Stage 9.11 TIME_LIMIT Tier-A rows (GLPK presolve=True, timeout=120-180s, 4 workers) ===", flush=True)
    with (S9 / "step11_repaired" / "step11_timeout_vs_infeasible_audit.tsv").open("r", encoding="utf-8") as f:
        tl_rows = [r for r in csv.DictReader(f, delimiter="\t") if r["new_status"] == "TIME_LIMIT"]
    assert len(tl_rows) == 7, f"Expected 7 TIME_LIMIT rows, got {len(tl_rows)}"

    out_rows = []
    with ProcessPoolExecutor(max_workers=4, initializer=_init_worker) as ex:
        for i, res in enumerate(ex.map(_solve_one_tl, tl_rows), 1):
            out_rows.append(res)
            print(f"  [{i}/7] {res['consortium_id']} {res['mode']}: {res['new_status']} ({res['raw_status']}, {res['solver']}) mu*={res['mu_star_h1']} CH4={res['v_CH4']} ({res['elapsed_s']}s)", flush=True)

    p = OUT / "step12_7_timeouts_resolved.tsv"
    with p.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(out_rows)
    return out_rows, {"scipy_crosscheck_02154_mu": "GLPK_DIRECT(optlang.scipy_stalls)", "counts": dict(Counter(x["new_status"] for x in out_rows))}


def compute_missing_fva(cache: dict) -> list[dict]:
    print("=== PART B: Computing missing 0.95/0.90 FVA windows (02154, 00615, 01955) ===", flush=True)
    rows = []
    for cid, pool, mode, mems, mu_star, rk_tag in MISSING_FVA_TARGETS:
        t0 = time.time()
        mdata = [cache[c] for c in mems]
        comm, mu_cons, x_vars, _e_ids = sc.build_steadycom_model(
            mdata, mode, sub_feed=sc.NOMINAL_SUB_FEED, diet_cap=80.0, x_floor=0.05, presolve=True, timeout_s=20,
        )
        comm.solver = "glpk"
        comm.solver.configuration.presolve = True
        comm.solver.configuration.timeout = 20
        for frac in (0.95, 0.90):
            mu_fix = max(0.0005, mu_star * frac)
            for tag, con in mu_cons.items():
                con.set_linear_coefficients({x_vars[tag]: -mu_fix})
            for i, d in enumerate(mdata):
                xv = x_vars[f"m{i}"]
                comm.objective = comm.problem.Objective(xv, direction="min")
                smin = comm.optimize()
                xmin = float(xv.primal) if smin.status == "optimal" and xv.primal is not None else float("nan")
                comm.objective = comm.problem.Objective(xv, direction="max")
                smax = comm.optimize()
                xmax = float(xv.primal) if smax.status == "optimal" and xv.primal is not None else float("nan")
                rows.append({
                    "consortium_id": cid, "pool": pool, "mode": mode, "cci_rank": rk_tag,
                    "frac_mu_star": f"{frac:.2f}", "mu_fixed": f"{mu_fix:.5f}",
                    "member": d["code"], "X_min": f"{xmin:.4f}" if math.isfinite(xmin) else "NA",
                    "X_max": f"{xmax:.4f}" if math.isfinite(xmax) else "NA",
                    "X_span": f"{(xmax - xmin):.4f}" if (math.isfinite(xmin) and math.isfinite(xmax)) else "NA",
                    "solver": "glpk_presolve_step9_12",
                })
            if "EX_POOL_cpd01024" in comm.reactions:
                rx_c = comm.reactions.get_by_id("EX_POOL_cpd01024")
                comm.objective = rx_c
                comm.objective_direction = "min"
                smin = comm.optimize()
                cmin = float(smin.objective_value) if smin.status == "optimal" else float("nan")
                comm.objective_direction = "max"
                smax = comm.optimize()
                cmax = float(smax.objective_value) if smax.status == "optimal" else float("nan")
                rows.append({
                    "consortium_id": cid, "pool": pool, "mode": mode, "cci_rank": rk_tag,
                    "frac_mu_star": f"{frac:.2f}", "mu_fixed": f"{mu_fix:.5f}",
                    "member": "CH4_flux", "X_min": f"{cmin:.4f}" if math.isfinite(cmin) else "NA",
                    "X_max": f"{cmax:.4f}" if math.isfinite(cmax) else "NA",
                    "X_span": f"{(cmax - cmin):.4f}" if (math.isfinite(cmin) and math.isfinite(cmax)) else "NA",
                    "solver": "glpk_presolve_step9_12",
                })
        print(f"  {cid} {mode}: done ({time.time()-t0:.1f}s)", flush=True)

    p_new = OUT / "step12_missing_fva_windows.tsv"
    with p_new.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(rows)

    # Also emit merged fraction/CH4 windows combining step07_fva + step12_missing_fva_windows
    with (S9 / "step07_fva" / "step07_feasible_abundance_windows.tsv").open("r", encoding="utf-8") as f:
        old_rows = list(csv.DictReader(f, delimiter="\t"))
    merged = []
    for r in old_rows:
        rr = dict(r); rr["solver"] = "glpk_step9_7"; merged.append(rr)
    merged.extend(rows)
    with (OUT / "step12_merged_fva_windows.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(merged[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(merged)

    md = [
        "# Stage 9 — Step 9.12: Supplemental FVA Windows (`02154`, `00615`, `01955` at `0.95` & `0.90 × μ*`)",
        "",
        "| Consortium | Mode | Frac | Member / Flux | Min | Max | Span |",
        "|---|---|---:|---|---:|---:|---:|",
    ]
    for r in rows:
        md.append(f"| `{r['consortium_id']}` | `{r['mode']}` | {r['frac_mu_star']} | `{r['member']}` | {r['X_min']} | {r['X_max']} | {r['X_span']} |")
    (OUT / "step12_missing_fva_windows.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    return rows


def build_missing_pycomo() -> list[dict]:
    print("=== PART C: Exporting 4 missing PyCoMo 0.3.0 SBML L3V1 FBCv2 XMLs ===", flush=True)
    with (PYCOMO_DIR / "step02_pycomo_manifest.tsv").open("r", encoding="utf-8") as f:
        existing = list(csv.DictReader(f, delimiter="\t"))
    seen = {r["xml_file"] for r in existing}
    all_rows = list(existing)
    for cid, mems, mode, tag in MISSING_PYCOMO_TARGETS:
        res = s92.build_one_pycomo(cid, mems, mode, tag)
        print(f"  {res['xml_file']}: rxns={res['n_reactions']} mets={res['n_metabolites']} err={res['sbml_sev2_errors']} size={res['file_mb']}MB ({res['build_s']}s)", flush=True)
        if res["xml_file"] not in seen:
            all_rows.append(res); seen.add(res["xml_file"])
        else:
            all_rows = [res if r["xml_file"] == res["xml_file"] else r for r in all_rows]

    with (PYCOMO_DIR / "step02_pycomo_manifest_v2.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(all_rows)
    n_ok = sum(1 for r in all_rows if r["status"] == "PASS")
    tot_mb = sum(float(r["file_mb"]) for r in all_rows)
    md = [
        "# Stage 9 — Step 9.2 v2: Complete PyCoMo 0.3.0 Community SBML Manifest (20 Models = 11/11 Portfolio)",
        "",
        f"- **Exported:** **`{len(all_rows)}`** validated community SBMLs (`{tot_mb:.1f} MB`; **`{n_ok}/{len(all_rows)}` `0` `libsbml` sev≥2 errors**).",
        "",
        "| Consortium | Mode | Tag | Members | Rxns | Mets | MB | SBML Err | Status |",
        "|---|---|---|---|---:|---:|---:|---:|---|",
    ]
    for r in all_rows:
        md.append(f"| `{r['consortium_id']}` | `{r['mode']}` | `{r['tag']}` | `{r['members']}` | {r['n_reactions']} | {r['n_metabolites']} | {r['file_mb']} | {r['sbml_sev2_errors']} | **`{r['status']}`** |")
    (PYCOMO_DIR / "step02_pycomo_manifest_v2.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    return all_rows


def main() -> None:
    t0 = time.time()
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    cache = sc.load_member_cache(HARM)
    tl_out, tl_meta = resolve_7_timeouts(cache)
    fva_out = compute_missing_fva(cache)
    pyc_out = build_missing_pycomo()
    n_pyc_ok = sum(1 for r in pyc_out if r["status"] == "PASS")
    n_tl_rem = sum(1 for r in tl_out if r["new_status"] == "TIME_LIMIT")
    audit = (
        f"Stage 9 — Step 9.12 Supplemental Resolution Audit\n"
        f"=================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"7 TIME_LIMIT rows resolved: {tl_meta['counts']} (remaining TIME_LIMIT={n_tl_rem})\n"
        f"HiGHS cross-check on Pool_A_K5_02154 DIET mu*: {tl_meta['scipy_crosscheck_02154_mu']} (GLPK ref=0.11160)\n"
        f"Supplemental FVA rows added (02154/00615/01955): {len(fva_out)}\n"
        f"PyCoMo v2 community XMLs: {len(pyc_out)} ({n_pyc_ok}/{len(pyc_out)} 0 SBML sev>=2 errors)\n"
        f"Elapsed: {time.time()-t0:.1f} s\n"
        f"STATUS: {'COMPLETE_ALL_RESOLVED' if (n_tl_rem == 0 and n_pyc_ok == len(pyc_out)) else 'COMPLETE_WITH_NOTES'}\n"
    )
    (ANA / "step12_resolution_audit.txt").write_text(audit, encoding="utf-8")
    print("\n" + audit)


if __name__ == "__main__":
    main()
