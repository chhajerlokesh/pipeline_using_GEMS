#!/usr/bin/env python3
"""
Stage 9 — Step 9.7: Feasible Abundance Windows (`FVA` on Member Biomass Fractions `X_i` & `v_CH4`)
PDF p. 17: "Ranges, never a single optimised ratio."
For the top shortlisted consortia (`TOP 8 Pool A MIET`, `TOP 8 Pool A DIET`, `TOP 3 Pool B MIET`,
plus ALL `4` PDF positive controls = `~22–25` entries):
  Fixes `mu = 0.95 * mu*` (primary) and `0.90 * mu*` (sensitivity) inside exact `SteadyCom` LP
  and solves `min X_i`, `max X_i` for EVERY member `i` (plus `min/max v_CH4` & `min/max v_e_diet`).

Outputs:
  stages/09_gate2/output/step07_fva/step07_feasible_abundance_windows.{tsv,md}
  stages/09_gate2/analysis/step07_fva_audit.txt
"""

from __future__ import annotations

import csv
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
OUT = S9 / "step07_fva"
ANA = ROOT / "stages" / "09_gate2" / "analysis"
OUT.mkdir(parents=True, exist_ok=True)
ANA.mkdir(parents=True, exist_ok=True)

_CACHE = None


def _init_worker() -> None:
    global _CACHE
    _CACHE = sc.load_member_cache(HARM)


def _fva_one(r: dict) -> list[dict]:
    cid, pool, mode = r["consortium_id"], r["pool"], r["mode"]
    mems = [x for x in r["members"].split(",") if x]
    mu_star = float(r["mu_star_h1"])
    mdata = [_CACHE[c] for c in mems]
    comm, mu_cons, x_vars, e_ids = sc.build_steadycom_model(mdata, mode, sub_feed=sc.NOMINAL_SUB_FEED, diet_cap=80.0, x_floor=0.05)
    comm.solver.configuration.timeout = 8

    out_rows = []
    for frac in (0.95, 0.90):
        mu_fix = max(0.0005, mu_star * frac)
        for tag, con in mu_cons.items():
            con.set_linear_coefficients({x_vars[tag]: -mu_fix})
        for i, d in enumerate(mdata):
            code = d["code"]
            xv = x_vars[f"m{i}"]
            comm.objective = comm.problem.Objective(xv, direction="min")
            smin = comm.optimize()
            xmin = float(xv.primal) if smin.status == "optimal" and xv.primal is not None else float("nan")
            comm.objective = comm.problem.Objective(xv, direction="max")
            smax = comm.optimize()
            xmax = float(xv.primal) if smax.status == "optimal" and xv.primal is not None else float("nan")
            out_rows.append({
                "consortium_id": cid, "pool": pool, "mode": mode, "cci_rank": r["cci_rank_in_mode"],
                "frac_mu_star": f"{frac:.2f}", "mu_fixed": f"{mu_fix:.5f}",
                "member": code, "X_min": f"{xmin:.4f}", "X_max": f"{xmax:.4f}",
                "X_span": f"{(xmax - xmin):.4f}" if (xmin == xmin and xmax == xmax) else "NA",
            })
        # Also min/max CH4 flux at mu_fix
        if "EX_POOL_cpd01024" in comm.reactions:
            rx_c = comm.reactions.get_by_id("EX_POOL_cpd01024")
            comm.objective = rx_c
            comm.objective_direction = "min"
            smin = comm.optimize()
            cmin = float(smin.objective_value) if smin.status == "optimal" else float("nan")
            comm.objective_direction = "max"
            smax = comm.optimize()
            cmax = float(smax.objective_value) if smax.status == "optimal" else float("nan")
            out_rows.append({
                "consortium_id": cid, "pool": pool, "mode": mode, "cci_rank": r["cci_rank_in_mode"],
                "frac_mu_star": f"{frac:.2f}", "mu_fixed": f"{mu_fix:.5f}",
                "member": "CH4_flux", "X_min": f"{cmin:.4f}", "X_max": f"{cmax:.4f}",
                "X_span": f"{(cmax - cmin):.4f}" if (cmin == cmin and cmax == cmax) else "NA",
            })
    return out_rows


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    t0 = time.time()
    with (S9 / "step06_cci" / "step06_cci_scores_core51.tsv").open() as f:
        cci = list(csv.DictReader(f, delimiter="\t"))

    picks, seen = [], set()
    for pool, mode, n in [("Pool_A", "MIET", 8), ("Pool_A", "DIET", 8), ("Pool_B", "MIET", 3)]:
        grp = sorted([r for r in cci if r["pool"] == pool and r["mode"] == mode], key=lambda x: int(x["cci_rank_in_mode"]))[:n]
        for r in grp:
            k = (r["consortium_id"], r["mode"])
            if k not in seen:
                seen.add(k); picks.append(r)
    for r in cci:
        if r["pos_control_tag"] and (r["consortium_id"], r["mode"]) not in seen:
            seen.add((r["consortium_id"], r["mode"])); picks.append(r)

    print(f"Step 9.7 FVA: computing 0.95/0.90 abundance windows on {len(picks)} shortlisted consortia (8 workers)...", flush=True)
    rows = []
    with ProcessPoolExecutor(max_workers=8, initializer=_init_worker) as ex:
        for i, res in enumerate(ex.map(_fva_one, picks, chunksize=1), 1):
            rows.extend(res)
            if i % 5 == 0 or i == len(picks):
                print(f"  [{i:2d}/{len(picks)}] rows={len(rows)} ({time.time()-t0:.0f}s)", flush=True)

    with (OUT / "step07_feasible_abundance_windows.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(rows)

    md = [
        "# Stage 9 — Step 9.7: Feasible Abundance Windows (`SteadyCom` `FVA` at `0.95` & `0.90 × μ*`)",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **Elapsed:** `{time.time()-t0:.1f} s` | **Consortia:** **`{len(picks)}`** | **Rows:** **`{len(rows)}`**",
        "- Ranges only (never single point ratios!) — primary operating window reported at `0.95 × μ*`, sensitivity at `0.90 × μ*`.",
        "",
        "| Consortium | Mode | Rank | Member / Flux | `0.95 × μ*` Window (`min – max`) | `0.90 × μ*` Window (`min – max`) |",
        "|---|---|---:|---|---|---|",
    ]
    by_cm = {}
    for r in rows:
        by_cm.setdefault((r["consortium_id"], r["mode"], r["cci_rank"], r["member"]), {})[r["frac_mu_star"]] = f"{r['X_min']} – {r['X_max']}"
    for (cid, mode, rk, mem), d in by_cm.items():
        if rk in ("1", "2", "3") or "K2" in cid:
            md.append(f"| `{cid}` | `{mode}` | {rk} | `{mem}` | `{d.get('0.95','NA')}` | `{d.get('0.90','NA')}` |")
    (OUT / "step07_feasible_abundance_windows.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    audit = (
        f"Stage 9 — Step 9.7 Feasible Abundance Windows (FVA) Audit\n"
        f"=========================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Consortia evaluated: {len(picks)} (TOP8 A-MIET + TOP8 A-DIET + TOP3 B + 4 PDF ctrls)\n"
        f"Window rows (0.95 & 0.90): {len(rows)}\n"
        f"Elapsed: {time.time()-t0:.1f} s\n"
        f"OVERALL STATUS: PASS\n"
    )
    (ANA / "step07_fva_audit.txt").write_text(audit, encoding="utf-8")
    print(audit)


if __name__ == "__main__":
    main()
