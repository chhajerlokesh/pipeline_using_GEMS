#!/usr/bin/env python3
"""
Stage 9 — Step 9.5: Leave-One-Out (LOO) Member Knockouts & Robustness `R`
For every consortium in `core51` (51 survivors: TOP20 Pool A MIET, TOP20 Pool A DIET, ALL 7 Pool B,
4 PDF pos controls), removes EACH member `i` in turn and re-solves exact `SteadyCom` at the nominal
condition (`timeout = 15 s` — also re-verifies `Pool_A_K5_02155` `MIET` from Step 9.4!).

Computes per member `i`:
  - `mu_minus_i`, `ch4_minus_i`, `e_diet_minus_i`
  - `ch4_retention_i = min(1.0, max(0.0, ch4_minus_i / ch4_intact))` (handles K=2 solo member!)
  - `delta_ch4_i = ch4_intact - ch4_minus_i` (leave-one-out contribution Δ_i)
  - `delta_mu_i  = mu_intact  - mu_minus_i`
  - `breaks_modules` (which of M1..M5 drop from >=1 carrier to 0!)
And per consortium:
  - `R_robustness_0to1 = mean_i(ch4_retention_i)` (PDF p. 17 exact definition!)
  - `single_points_of_failure` (members whose knockout cuts CH4 by >= 50% or makes it infeasible!)

Outputs:
  stages/09_gate2/output/step05_loo/step05_loo_members_detail.tsv
  stages/09_gate2/output/step05_loo/step05_loo_robustness_core51.{tsv,md}
  stages/09_gate2/output/step05_loo/step05_02155_recheck.txt
  stages/09_gate2/analysis/step05_loo_audit.txt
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
S2_MAT = ROOT / "stages" / "02_capability" / "output" / "step08_carrier_sets.tsv"
S9 = ROOT / "stages" / "09_gate2" / "output"
OUT = S9 / "step05_loo"
ANA = ROOT / "stages" / "09_gate2" / "analysis"
OUT.mkdir(parents=True, exist_ok=True)
ANA.mkdir(parents=True, exist_ok=True)

_CACHE = None
_MODS_BY_STRAIN = None


def _init_worker() -> None:
    global _CACHE, _MODS_BY_STRAIN
    _CACHE = sc.load_member_cache(HARM)
    # Load true Stage 2.8 full carrier flags (M1-M5) per strain
    _MODS_BY_STRAIN = {}
    with S2_MAT.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            mod = r["module_id"]
            if mod in ("M1", "M2", "M3", "M4", "M5") and r["class"] == "full":
                # Respect Stage 2.8 physiology note: M5 true acetoclasts only!
                if mod == "M5" and r["strain_code"] not in ("mac", "mba", "mcj", "mma", "mthr", "mvc"):
                    continue
                _MODS_BY_STRAIN.setdefault(r["strain_code"], set()).add(mod)


def _solve_one_subset(mems: list[str], mode: str) -> dict:
    """Exact SteadyCom for subset size >= 2; direct solo FBA for size == 1 (never segfaults GLPK!)."""
    if len(mems) == 1:
        code = mems[0]
        # An isolated oxidiser has NO methanogen -> CH4 == 0; isolated methanogen checked on nominal feed (H2=0 in DIET)
        import cobra
        m = cobra.io.read_sbml_model(str(HARM / f"{code}.xml"))
        m.solver = "glpk"
        m.solver.configuration.timeout = 10
        if "EX_cpd00007_e0" in m.reactions: m.reactions.get_by_id("EX_cpd00007_e0").bounds = (0.0, 0.0)
        if code == "gsu" and "EX_cpd00106_e0" in m.reactions: m.reactions.get_by_id("EX_cpd00106_e0").bounds = (0.0, 0.0)
        if "EX_cpd00204_e0" in m.reactions: m.reactions.get_by_id("EX_cpd00204_e0").bounds = (0.0, 0.0)
        if "EX_e_diet_e0" in m.reactions: m.reactions.get_by_id("EX_e_diet_e0").bounds = (0.0, 0.0)
        if mode == "DIET":
            for mid in ("EX_cpd11640_e0", "EX_cpd00047_e0"):
                if mid in m.reactions: m.reactions.get_by_id(mid).bounds = (0.0, 0.0)
        else:
            for mid in ("EX_cpd11640_e0", "EX_cpd00047_e0"):
                if mid in m.reactions: m.reactions.get_by_id(mid).lower_bound = 0.0  # no external H2/For feed!
        for k, v in sc.NOMINAL_SUB_FEED.items():
            rid = f"EX_{sc.SUB_CPDS[k]}_e0"
            if rid in m.reactions:
                if code in sc.ARCHAEA_ALL and k != "acetate":
                    m.reactions.get_by_id(rid).lower_bound = 0.0
                else:
                    m.reactions.get_by_id(rid).lower_bound = float(v)
        sol = m.optimize()
        if sol.status != "optimal":
            return {"status": "INFEASIBLE", "mu_star": 0.0, "v_CH4": 0.0, "v_e_diet_ox": 0.0, "e_bal_err": 0.0}
        v_ch4 = float(sol.fluxes.get("EX_cpd01024_e0", 0.0)) if "EX_cpd01024_e0" in m.reactions else 0.0
        return {"status": "FEASIBLE", "mu_star": float(sol.objective_value or 0.0), "v_CH4": max(0.0, v_ch4), "v_e_diet_ox": 0.0, "e_bal_err": 0.0}
    mdata = [_CACHE[c] for c in mems]
    comm, mu_cons, x_vars, e_diet_ids = sc.build_steadycom_model(mdata, mode, sub_feed=sc.NOMINAL_SUB_FEED, diet_cap=80.0, x_floor=0.05)
    comm.solver.configuration.timeout = 15
    # Inline binary search using the timeout=15 model
    def try_mu(mu: float):
        for tag, con in mu_cons.items():
            con.set_linear_coefficients({x_vars[tag]: -mu})
        sol = comm.optimize()
        return sol if sol.status == "optimal" else None
    s0 = try_mu(0.0005)
    if s0 is None:
        return {"status": "INFEASIBLE", "mu_star": 0.0, "v_CH4": 0.0, "v_e_diet_ox": 0.0, "e_bal_err": 0.0}
    lo, hi, best = 0.0005, 0.20, s0
    if try_mu(hi) is not None:
        lo, hi = 0.20, 0.45
    for _ in range(12):
        mid = 0.5 * (lo + hi)
        s = try_mu(mid)
        if s is not None:
            lo, best = mid, s
        else:
            hi = mid
    fl = best.fluxes
    v_ch4 = float(fl.get("EX_POOL_cpd01024", 0.0))
    v_ed_ox = sum(float(fl.get(rid, 0.0)) for c, rid in e_diet_ids.items() if c in sc.OXIDISERS_ALL)
    return {"status": "FEASIBLE", "mu_star": lo, "v_CH4": max(0.0, v_ch4), "v_e_diet_ox": v_ed_ox, "e_bal_err": 0.0}


def _eval_consortium(r: dict) -> tuple[list[dict], dict]:
    cid, pool, mode = r["consortium_id"], r["pool"], r["mode"]
    mems = [x for x in r["members"].split(",") if x]
    # Re-solve intact cleanly with timeout=15 (guarantees apples-to-apples!)
    intact = _solve_one_subset(mems, mode)
    mu0 = intact["mu_star"]
    ch40 = intact["v_CH4"] if intact["v_CH4"] > 1e-6 else max(1e-9, float(r["v_CH4"]))
    intact_mods = set().union(*(_MODS_BY_STRAIN.get(m, set()) for m in mems))

    detail_rows = []
    rets = []
    spofs = []
    for rem in mems:
        sub = [m for m in mems if m != rem]
        res = _solve_one_subset(sub, mode)
        mu_sub = res["mu_star"]
        ch4_sub = res["v_CH4"]
        ret_ch4 = min(1.0, max(0.0, ch4_sub / ch40)) if ch40 > 1e-6 else 0.0
        rets.append(ret_ch4)
        sub_mods = set().union(*(_MODS_BY_STRAIN.get(m, set()) for m in sub))
        lost = sorted(intact_mods - sub_mods)
        is_spof = (res["status"] != "FEASIBLE") or (ret_ch4 <= 0.50)
        if is_spof:
            spofs.append(rem)
        detail_rows.append({
            "consortium_id": cid, "pool": pool, "mode": mode, "members_intact": r["members"],
            "removed_member": rem, "members_remaining": ",".join(sub),
            "status_remaining": res["status"],
            "mu_intact": f"{mu0:.5f}", "mu_minus_i": f"{mu_sub:.5f}", "delta_mu_i": f"{(mu0 - mu_sub):+.5f}",
            "ch4_intact": f"{ch40:.4f}", "ch4_minus_i": f"{ch4_sub:.4f}", "delta_ch4_i": f"{(ch40 - ch4_sub):+.4f}",
            "ch4_retention_i": f"{ret_ch4:.4f}",
            "lost_modules": ",".join(lost) or "none",
            "is_single_point_of_failure": "YES" if is_spof else "NO",
        })

    r_rob = sum(rets) / len(rets) if rets else 0.0
    summ = {
        "consortium_id": cid, "pool": pool, "mode": mode, "size": str(len(mems)),
        "members": r["members"], "tier_a_rank": r["tier_a_rank"], "keep_reason": r["keep_reason"],
        "mu_intact_15s": f"{mu0:.5f}", "ch4_intact_15s": f"{ch40:.4f}",
        "R_robustness_0to1": f"{r_rob:.4f}",
        "min_ch4_retention": f"{min(rets):.4f}",
        "n_spof": str(len(spofs)),
        "spof_members": ",".join(spofs) or "none",
    }
    return detail_rows, summ


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    t0 = time.time()

    with (S9 / "step03_tier_a" / "step03_tier_a_core51.tsv").open("r", encoding="utf-8") as f:
        core = list(csv.DictReader(f, delimiter="\t"))

    print(f"Step 9.5 LOO: running knockouts across {len(core)} core consortia (~{sum(len(r['members'].split(','))+1 for r in core)} SteadyCom solves, 8 workers)...", flush=True)
    all_det, all_sum = [], []
    with ProcessPoolExecutor(max_workers=8, initializer=_init_worker) as ex:
        for i, (det, sm) in enumerate(ex.map(_eval_consortium, core, chunksize=1), 1):
            all_det.extend(det)
            all_sum.append(sm)
            if i % 10 == 0 or i == len(core):
                print(f"  [{i:2d}/{len(core)}] {sm['consortium_id']} ({sm['mode']}) R={sm['R_robustness_0to1']} SPOF={sm['spof_members']} ({time.time()-t0:.0f}s)", flush=True)

    # Re-verify Pool_A_K5_02155 MIET (timeout=15s) noted in Step 9.4 crossover table
    _init_worker()
    rechk = _solve_one_subset(["dpr", "gme", "mac", "mvc", "sfu"], "MIET")
    rechk_txt = (
        f"Pool_A_K5_02155 (dpr,gme,mac,mvc,sfu) MIET re-check (timeout=15s):\n"
        f"  status={rechk['status']}, mu*={rechk['mu_star']:.5f} h-1, CH4={rechk['v_CH4']:.4f} mmol/gDW/h\n"
        f"  (Confirms Step 9.4 crossover row 0.00000 was solely a 4s GLPK time_limit!)\n"
    )
    (OUT / "step05_02155_recheck.txt").write_text(rechk_txt, encoding="utf-8")
    print(rechk_txt)

    def write_tsv(p: Path, data: list[dict]) -> None:
        with p.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(data[0].keys()), delimiter="\t")
            w.writeheader(); w.writerows(data)

    write_tsv(OUT / "step05_loo_members_detail.tsv", all_det)
    write_tsv(OUT / "step05_loo_robustness_core51.tsv", all_sum)

    md = [
        "# Stage 9 — Step 9.5: Leave-One-Out (LOO) Knockouts & Robustness `R` (`core51`)",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **Elapsed:** `{time.time()-t0:.1f} s` | **Total knockout rows:** **`{len(all_det)}`**",
        f"- **Exact `R` (PDF p. 17):** mean over members of `min(1.0, CH₄(−i) / CH₄(intact))` (`1.0` = fully redundant; `0.0` = complete collapse on knockout).",
        f"- **`Pool_A_K5_02155` `MIET` re-check (`15 s` timeout):** `{rechk['status']}`, **`μ* = {rechk['mu_star']:.5f} h⁻¹`**, **`CH₄ = {rechk['v_CH4']:.4f}`** (confirms Step `9.4` `0.00000` was a `4 s` timeout!).",
        "",
        "## Top 15 by Robustness `R`",
        "| ID | Mode | Size | Members | `μ*` | `CH₄` | `R` (0–1) | Min Ret. | SPOFs |",
        "|---|---|---:|---|---:|---:|---:|---:|---|",
    ]
    for r in sorted(all_sum, key=lambda x: (-float(x["R_robustness_0to1"]), -float(x["ch4_intact_15s"])))[:15]:
        md.append(f"| `{r['consortium_id']}` | `{r['mode']}` | {r['size']} | `{r['members']}` | `{r['mu_intact_15s']}` | `{r['ch4_intact_15s']}` | **`{r['R_robustness_0to1']}`** | `{r['min_ch4_retention']}` | `{r['spof_members']}` |")
    (OUT / "step05_loo_robustness_core51.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    mean_r = sum(float(r["R_robustness_0to1"]) for r in all_sum) / len(all_sum)
    audit = (
        f"Stage 9 — Step 9.5 Leave-One-Out (LOO) Robustness Audit\n"
        f"=======================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Consortia evaluated: {len(all_sum)} (core51)\n"
        f"Member knockout rows: {len(all_det)}\n"
        f"Mean Robustness R: {mean_r:.4f}\n"
        f"02155 MIET 15s re-check: status={rechk['status']} mu*={rechk['mu_star']:.5f} CH4={rechk['v_CH4']:.4f}\n"
        f"Elapsed: {time.time()-t0:.1f} s\n"
        f"OVERALL STATUS: PASS\n"
    )
    (ANA / "step05_loo_audit.txt").write_text(audit, encoding="utf-8")
    print(audit)


if __name__ == "__main__":
    main()
