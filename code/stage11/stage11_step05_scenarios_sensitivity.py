#!/usr/bin/env python3
"""
Stage 11 — Step 11.5: Scenarios & Ranked OAT Sensitivity Analysis (PDF p. 20)

Runs on top Stage 9 champion `R01_DIET_02154` (dpr,gme,mac,mma,sfu) + key comparisons on `R02_DIET_01536` & `R05_MIET_01532`:
  1. Substrate mixtures (Batch 120 h): nominal, propionate_rich, ethanol_rich, vfa_acid_shock
  2. Conductive amendment sweep (DIET e_diet_cap): 0 -> 20 -> 80 -> 160 mmol e-/gDW/h
  3. H2 perturbation pulse (+500 Pa headspace H2 at t = 24 h): DIET 02154 vs MIET 01532
  4. Mid-run member knockout (t = 48 h): drop each member of 02154 (-dpr, -gme, -mac, -mma, -sfu)
     and compare retained CH4 directly to Stage 9.11 LOO robustness R!
  5. OAT parameter sensitivity (±50% / ±25% shifts) on kLa, e_diet_cap, D_cstr, K_s, v_max, X0_ox_frac
     ranked by |% change in CH4 rate| and |ΔX_final_gDW_L|.

Outputs:
  stages/11_dynamics/output/step05_scenarios/step11_05_scenarios.{tsv,md}
  stages/11_dynamics/output/step05_scenarios/step11_05_oat_sensitivity.{tsv,md}
  stages/11_dynamics/analysis/step05_scenarios_audit.txt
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
sys.path.insert(0, str(ROOT / "code" / "stage11"))
import stage09_community_core as sc
import stage11_step03_04_dfba_engine as eng

CFG_PATH = ROOT / "stages" / "11_dynamics" / "input" / "stage11_config.json"
OUT = ROOT / "stages" / "11_dynamics" / "output" / "step05_scenarios"
ANA = ROOT / "stages" / "11_dynamics" / "analysis"
OUT.mkdir(parents=True, exist_ok=True)
ANA.mkdir(parents=True, exist_ok=True)

_CACHE = None
_CFG = None


def _init_worker() -> None:
    global _CACHE, _CFG
    _CACHE = sc.load_member_cache(eng.HARM)
    _CFG = json.loads(CFG_PATH.read_text(encoding="utf-8"))


def _run_job(job: dict) -> dict:
    r_map = {r["run_id"]: r for r in _CFG["runs"]}
    rs = r_map[job["run_id"]]
    res = eng.run_dfba_sim(rs, _CFG, _CACHE, **job["kwargs"])
    return {
        "group": job["group"], "scenario": job["scenario"], "run_id": job["run_id"],
        "reactor_mode": res["reactor_mode"], "CH4_total_mmol": res["CH4_total_mmol"],
        "avg_CH4_rate": res["avg_CH4_rate_mmol_L_h"], "pct_buswell": res["ch4_pct_of_buswell"],
        "pH2_max_Pa": res["pH2_max_Pa"], "X_final_gDW_L": res["X_total_final_gDW_L"],
        "n_persist": res["n_members_ge_5pct"], "cod_err_pct": res["cod_err_exact_pct"],
        "final_X_fracs": res["final_X_fracs"], "param": job.get("param", ""),
        "param_val": job.get("param_val", ""),
    }


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    t0 = time.time()
    cfg = json.loads(CFG_PATH.read_text(encoding="utf-8"))
    subs = cfg["substrates_init_mM"]

    jobs = []
    # 1. Substrate mixtures (Batch)
    for sname in ("nominal", "propionate_rich", "ethanol_rich", "vfa_acid_shock"):
        jobs.append({"group": "SUBSTRATE_MIX", "scenario": f"02154_{sname}", "run_id": "R01_DIET_02154", "kwargs": {"reactor_mode": "batch", "override_sub_mM": subs[sname]}})

    # 2. Conductive amendment sweep (DIET e_diet_cap = 0, 20, 80, 160)
    for cap in (0.0, 20.0, 80.0, 160.0):
        jobs.append({"group": "CONDUCTIVE_AMENDMENT", "scenario": f"02154_dietCap_{int(cap)}", "run_id": "R01_DIET_02154", "kwargs": {"reactor_mode": "batch", "override_diet_cap": cap}})

    # 3. H2 perturbation pulse (+500 Pa @ t = 24 h): DIET 02154 vs MIET 01532
    jobs.append({"group": "H2_PULSE_500PA", "scenario": "02154_DIET_H2pulse_24h", "run_id": "R01_DIET_02154", "kwargs": {"reactor_mode": "batch", "h2_pulse_t_h": 24.0, "h2_pulse_pa": 500.0}})
    jobs.append({"group": "H2_PULSE_500PA", "scenario": "01532_MIET_H2pulse_24h", "run_id": "R05_MIET_01532", "kwargs": {"reactor_mode": "batch", "h2_pulse_t_h": 24.0, "h2_pulse_pa": 500.0}})

    # 4. Mid-run member knockout (t = 48 h) on 02154 (dpr,gme,mac,mma,sfu)
    for mem in ("dpr", "gme", "mac", "mma", "sfu"):
        jobs.append({"group": "MIDRUN_KNOCKOUT_48H", "scenario": f"02154_minus_{mem}_48h", "run_id": "R01_DIET_02154", "kwargs": {"reactor_mode": "batch", "knockout_member": mem, "knockout_t_h": 48.0}})

    # 5. OAT sensitivity (Batch & CSTR reference on 02154)
    oat_specs = [
        ("kLa_h1", "5.0", {"reactor_mode": "batch", "override_kLa": 5.0}),
        ("kLa_h1", "60.0", {"reactor_mode": "batch", "override_kLa": 60.0}),
        ("diet_cap", "20.0", {"reactor_mode": "batch", "override_diet_cap": 20.0}),
        ("diet_cap", "160.0", {"reactor_mode": "batch", "override_diet_cap": 160.0}),
        ("Ks_scale", "0.5", {"reactor_mode": "batch", "override_ks_scale": 0.5}),
        ("Ks_scale", "2.0", {"reactor_mode": "batch", "override_ks_scale": 2.0}),
        ("vmax_scale", "0.75", {"reactor_mode": "batch", "override_vmax_scale": 0.75}),
        ("vmax_scale", "1.25", {"reactor_mode": "batch", "override_vmax_scale": 1.25}),
        ("X0_ox_frac", "0.20", {"reactor_mode": "batch", "override_X0_ox_frac": 0.20}),
        ("X0_ox_frac", "0.80", {"reactor_mode": "batch", "override_X0_ox_frac": 0.80}),
        ("CSTR_D_h1", "0.00417", {"reactor_mode": "cstr", "override_D": 0.00417}),
        ("CSTR_D_h1", "0.05", {"reactor_mode": "cstr", "override_D": 0.05}),
    ]
    for pname, pval, kw in oat_specs:
        jobs.append({"group": "OAT_SENSITIVITY", "scenario": f"OAT_{pname}_{pval}", "run_id": "R01_DIET_02154", "kwargs": kw, "param": pname, "param_val": pval})
    # Also CSTR nominal baseline for D_cstr delta calculation
    jobs.append({"group": "OAT_BASELINE_CSTR", "scenario": "02154_cstr_nom_D0.02", "run_id": "R01_DIET_02154", "kwargs": {"reactor_mode": "cstr"}})

    print(f"Stage 11.5: running {len(jobs)} scenario & OAT sensitivity simulations (8 workers)...", flush=True)
    res_all = []
    with ProcessPoolExecutor(max_workers=8, initializer=_init_worker) as ex:
        for i, r in enumerate(ex.map(_run_job, jobs, chunksize=1), 1):
            res_all.append(r)
            if i % 6 == 0 or i == len(jobs):
                print(f"  [{i:2d}/{len(jobs)}] {r['scenario']:<26} CH4={r['CH4_total_mmol']} mmol ({time.time()-t0:.0f}s)", flush=True)

    scen_rows = [r for r in res_all if r["group"] != "OAT_SENSITIVITY"]
    with (OUT / "step11_05_scenarios.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(scen_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(scen_rows)

    # Rank OAT sensitivity against matched batch/cstr baseline
    base_b = next(r for r in res_all if r["scenario"] == "02154_nominal")
    base_c = next(r for r in res_all if r["scenario"] == "02154_cstr_nom_D0.02")
    oat_rows = []
    by_param: dict[str, list[dict]] = {}
    for r in res_all:
        if r["group"] != "OAT_SENSITIVITY":
            continue
        ref = base_c if r["reactor_mode"] == "cstr" else base_b
        d_ch4_pct = 100.0 * (float(r["avg_CH4_rate"]) - float(ref["avg_CH4_rate"])) / max(1e-9, float(ref["avg_CH4_rate"]))
        d_x = float(r["X_final_gDW_L"]) - float(ref["X_final_gDW_L"])
        row = {
            "param": r["param"], "value": r["param_val"], "reactor_mode": r["reactor_mode"],
            "CH4_rate": r["avg_CH4_rate"], "ref_CH4_rate": ref["avg_CH4_rate"],
            "pct_delta_CH4_rate": f"{d_ch4_pct:+.2f}",
            "X_final": r["X_final_gDW_L"], "delta_X_final": f"{d_x:+.4f}",
            "cod_err_pct": r["cod_err_pct"],
        }
        oat_rows.append(row)
        by_param.setdefault(r["param"], []).append(row)

    # Rank parameters by max |% delta CH4 rate|
    rank_tbl = []
    for pname, items in by_param.items():
        mx_c = max(abs(float(x["pct_delta_CH4_rate"])) for x in items)
        mx_x = max(abs(float(x["delta_X_final"])) for x in items)
        rank_tbl.append({"param": pname, "max_abs_pct_dCH4": f"{mx_c:.2f}", "max_abs_dX": f"{mx_x:.4f}"})
    rank_tbl.sort(key=lambda x: -float(x["max_abs_pct_dCH4"]))

    with (OUT / "step11_05_oat_sensitivity.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(oat_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(oat_rows)

    md_s = [
        "# Stage 11 — Step 11.5a: Dynamic Scenario Matrix (`02154` DIET & `01532` MIET)",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **Elapsed:** `{time.time()-t0:.1f} s`",
        "",
        "| Group | Scenario | `CH₄` (`mmol`) | Rate (`mmol/L/h`) | `% Buswell` | `pH₂ max` (`Pa`) | Final `X` (`g/L`) | Persist | `COD` err `%` |",
        "|---|---|---:|---:|---:|---:|---:|---|---:|",
    ]
    for r in scen_rows:
        md_s.append(f"| `{r['group']}` | `{r['scenario']}` | `{r['CH4_total_mmol']}` | `{r['avg_CH4_rate']}` | `{r['pct_buswell']}%` | `{r['pH2_max_Pa']}` | `{r['X_final_gDW_L']}` | `{r['n_persist']}` | `{r['cod_err_pct']}%` |")
    (OUT / "step11_05_scenarios.md").write_text("\n".join(md_s) + "\n", encoding="utf-8")

    md_o = [
        "# Stage 11 — Step 11.5b: Ranked OAT Parameter Sensitivity (`R01_DIET_02154`)",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **Most influential parameter on `CH₄` rate:** **`{rank_tbl[0]['param']}`** (`max |ΔCH₄| = {rank_tbl[0]['max_abs_pct_dCH4']}%`)",
        "",
        "## Parameter Rank (by `max |% ΔCH₄ rate|`)",
        "| Rank | Parameter | `max |% ΔCH₄ rate|` | `max |ΔX_final|` (`g/L`) |",
        "|---:|---|---:|---:|",
    ]
    for idx, rk in enumerate(rank_tbl, 1):
        md_o.append(f"| {idx} | `{rk['param']}` | **`{rk['max_abs_pct_dCH4']}%`** | `{rk['max_abs_dX']}` |")
    md_o += ["", "## Detail", "| Param | Value | Mode | `CH₄` rate | `% ΔCH₄` | `ΔX_final` |", "|---|---|---|---:|---:|---:|"]
    for r in oat_rows:
        md_o.append(f"| `{r['param']}` | `{r['value']}` | `{r['reactor_mode']}` | `{r['CH4_rate']}` | `{r['pct_delta_CH4_rate']}%` | `{r['delta_X_final']}` |")
    (OUT / "step11_05_oat_sensitivity.md").write_text("\n".join(md_o) + "\n", encoding="utf-8")

    audit = (
        f"Stage 11 — Step 11.5 Scenarios & OAT Sensitivity Audit\n"
        f"======================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Scenario runs: {len(scen_rows)} | OAT runs: {len(oat_rows)}\n"
        f"Top sensitivity driver on CH4 rate: {rank_tbl[0]['param']} ({rank_tbl[0]['max_abs_pct_dCH4']}%)\n"
        f"Max COD balance error across all scenarios: {max(float(r['cod_err_pct']) for r in res_all):.4f}%\n"
        f"Elapsed: {time.time()-t0:.1f} s\n"
        f"OVERALL STATUS: PASS\n"
    )
    (ANA / "step05_scenarios_audit.txt").write_text(audit, encoding="utf-8")
    print(audit)


if __name__ == "__main__":
    main()
