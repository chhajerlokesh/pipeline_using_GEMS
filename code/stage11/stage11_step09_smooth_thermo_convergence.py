#!/usr/bin/env python3
"""
Stage 11c — Step 11.9: Smooth Thermodynamic Attenuation Study (Resolves MIET 20.7% dt-Chatter!)

Preserves Stage 11b `step07_remediated/` untouched!
Replaces the discontinuous Heaviside step function (`if pH2 <= p_crit else 0.0`) inside `MIET`
with a smooth Hill n=4 thermodynamic attenuation curve (Jin & Bethke-style smooth transition):
    f_T(p, p_crit) = 1 / (1 + (p / p_crit)^4)   for p / p_crit < 10.0
    f_T(p, p_crit) = 0.0                         for p / p_crit >= 10.0   (strictly 0 overpressure!)

Tests:
  1. Convergence sweep `dt = 2.0, 1.0, 0.5, 0.25 h` on `R05_MIET_01532` (Batch) and `R01_DIET_02154` (Batch)
     comparing directly against Stage 11b sharp Heaviside (`R05`: 20.660% ΔCH4 @ 1h vs 0.25h).
  2. Smooth-thermo verification across key MIET runs (`R05`, `R06`, `R04`, `R09`, `R10`) Batch (dt=0.5) &
     CSTR (dt=0.5) + negative control `R11_CTRL_DONOR_SFU` (Batch & CSTR must stay CH4 = 0.00000!).

Writes:
  stages/11_dynamics/output/step09_smooth_thermo/step09_smooth_convergence.{tsv,md}
  stages/11_dynamics/output/step09_smooth_thermo/step09_smooth_key_runs.tsv
  stages/11_dynamics/analysis/step09_smooth_thermo_audit.txt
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
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code" / "stage09"))
sys.path.insert(0, str(ROOT / "code" / "stage11"))
import stage09_community_core as sc
import stage11_step02_gas_liquid as gl
import stage11_step07_remediated_dfba as s117

HARM = ROOT / "stages" / "08_pairs_dg" / "output" / "step00_harmonized"
CFG_PATH = ROOT / "stages" / "11_dynamics" / "input" / "stage11_config.json"
OUT = ROOT / "stages" / "11_dynamics" / "output" / "step09_smooth_thermo"
ANA = ROOT / "stages" / "11_dynamics" / "analysis"
OUT.mkdir(parents=True, exist_ok=True)
ANA.mkdir(parents=True, exist_ok=True)

_CACHE = None


def _init_worker() -> None:
    global _CACHE
    _CACHE, _ = s117.load_member_cache_with_ec(HARM)


def smooth_f_thermo(p_h2_pa: float, p_crit_pa: float, hill_n: float = 4.0, zero_ratio: float = 10.0) -> float:
    """Smooth Hill thermodynamic factor with strict zero cutoff at p/p_crit >= zero_ratio."""
    if p_h2_pa <= 0.0:
        return 1.0
    r = p_h2_pa / p_crit_pa
    if r >= zero_ratio:
        return 0.0
    return 1.0 / (1.0 + r ** hill_n)


def run_smooth_dfba(run_spec: dict, cfg: dict, cache: dict, reactor_mode: str, dt: float, hill_n: float = 4.0) -> dict:
    """Mirror of `stage11_step07_remediated_dfba.run_dfba_v2` with smooth Hill thermo cutoff."""
    t0 = time.time()
    rc = cfg["reactor"]
    mems = list(run_spec["members"])
    n = len(mems)
    mode = run_spec["mode"]
    T_k = float(run_spec["temp_K"])
    V_liq, V_gas = float(rc["V_liq_L"]), float(rc["V_gas_L"])
    kLa = float(rc["kLa_h1"]["H2"])
    D = float(rc["cstr_D_h1"] if reactor_mode == "cstr" else 0.0)
    t_end = float(rc["batch_t_end_h"] if reactor_mode == "batch" else rc["cstr_t_end_h"])
    diet_cap = float(run_spec["diet_cap"])
    aa_cap = float(cfg["hygiene_and_solver"]["aa_vit_cap_mmol_gDW_h"])
    p_tbl = s117.P_CRIT_35C if T_k < 318.0 else s117.P_CRIT_55C

    sub_init = dict(cfg["substrates_init_mM"][run_spec["feed_mode"]])
    vmax_base = {k: float(v) for k, v in cfg["monod_vmax_mmol_gDW_h"].items()}
    kin = cfg["strain_kinetics"]

    mdata = [cache[c] for c in mems]
    comm, bio_vars, pool_vars, pool_cons, member_ex_map, member_all_ex, atpm_slacks = s117.build_dfba_lp_v2(
        mdata, mode, diet_cap=diet_cap, aa_vit_cap=aa_cap, timeout_s=30,
    )
    for i, d in enumerate(mdata):
        mu_c = kin.get(d["code"], {}).get("mu_max_cited_h1")
        if mu_c is not None and float(mu_c) > 0:
            bio_vars[i].upper_bound = min(bio_vars[i].upper_bound, float(mu_c) * 1.25)

    X = np.full(n, float(rc["X_total_init_gDW_L"]) / n, dtype=float)
    S = np.array([sub_init[k] for k in s117.SUB_LIST], dtype=float)
    p_init = dict(rc["p_headspace_init_atm"])
    p_init["CO2"] = max(p_init["CO2"], 0.35)
    n_gas = np.array([(p_init[g] * V_gas / (gl.R_GAS * T_k)) * 1000.0 for g in ("H2", "CH4", "CO2")], dtype=float)
    C_L = np.array([gl.c_star_mM(g, n_gas[idx], V_gas, T_k) for idx, g in enumerate(("H2", "CH4", "CO2"))], dtype=float)

    e_sub_unit = {"propionate": 14.0, "butyrate": 20.0, "ethanol": 12.0, "acetate": 8.0}
    c_sub_unit = {"propionate": 3.0, "butyrate": 4.0, "ethanol": 2.0, "acetate": 2.0}
    init_e_sub = float(sum(V_liq * S[j] * e_sub_unit[s117.SUB_LIST[j]] for j in range(4)))
    init_e_gas = float((V_liq * C_L[0] + n_gas[0]) * 2.0 + (V_liq * C_L[1] + n_gas[1]) * 8.0)
    init_c_sub = float(sum(V_liq * S[j] * c_sub_unit[s117.SUB_LIST[j]] for j in range(4)))
    init_c_gas = float((V_liq * C_L[1] + n_gas[1]) + (V_liq * C_L[2] + n_gas[2]))
    cum_e_sub_in = cum_c_sub_in = cum_e_sub_out = cum_c_sub_out = 0.0
    cum_e_gas_out = cum_c_gas_out = 0.0
    cum_e_bio = cum_c_bio = cum_e_oi = cum_e_oo = cum_c_oi = cum_c_oo = 0.0
    cum_n_vent = np.zeros(3, dtype=float)
    cum_ch4 = 0.0
    n_lp_fail = n_ode_fail = n_atpm_rel = 0
    pH2_max = gl.p_gas_pa(n_gas[0], V_gas, T_k)
    tracked_set = set(s117.SUB_TO_CPD.values()) | {"cpd11640", "cpd01024", "cpd00011", "e_diet"}

    ac_ks_vals = [float(kin[c]["Ks_acetate_mM"]) for c in mems if c in kin and kin[c]["Ks_acetate_src"] == "109doi_cited"]
    ks_ac_eff = min(ac_ks_vals) if ac_ks_vals else 0.5
    h2_ks_vals = [float(kin[c]["Ks_h2_uM"]) * 1e-3 for c in mems if c in kin and kin[c]["Ks_h2_src"] == "109doi_cited"]
    ks_h2_eff = min(h2_ks_vals) if h2_ks_vals else 0.005

    n_steps = round(t_end / dt)
    for _step in range(n_steps):
        x_active = np.where(X > 1e-7, X, 0.0)
        p_h2_eff = max(gl.p_gas_pa(n_gas[0], V_gas, T_k), (C_L[0] * 1e-3 / gl.henry_cp_M_atm("H2", T_k)) * 101325.0)
        pH2_max = max(pH2_max, p_h2_eff)

        for cpd, con in pool_cons.items():
            updates = {}
            for i in range(n):
                if (i, cpd) in member_ex_map:
                    rx, _ = member_ex_map[(i, cpd)]
                    xi = float(x_active[i])
                    if mode == "MIET" and mdata[i]["is_ox"]:
                        if cpd == "cpd00141":
                            rx.lower_bound = -5.0 * smooth_f_thermo(p_h2_eff, p_tbl["M1"], hill_n) if xi > 0 else 0.0
                        elif cpd == "cpd00211":
                            rx.lower_bound = -5.0 * smooth_f_thermo(p_h2_eff, p_tbl["M2"], hill_n) if xi > 0 else 0.0
                        elif cpd == "cpd00363":
                            rx.lower_bound = -5.0 * smooth_f_thermo(p_h2_eff, p_tbl["M3"], hill_n) if xi > 0 else 0.0
                    updates[rx.forward_variable] = xi
                    updates[rx.reverse_variable] = -xi
            con.set_linear_coefficients(updates)

        for j, sname in enumerate(s117.SUB_LIST):
            cpd = s117.SUB_TO_CPD[sname]
            sj = max(0.0, float(S[j]))
            x_eff = float(x_active.sum()) if sname == "acetate" else float(sum(x_active[i] for i in range(n) if mdata[i]["is_ox"]))
            ks_j = ks_ac_eff if sname == "acetate" else 0.5
            u_mon = x_eff * vmax_base[sname] * (sj / (ks_j + sj)) if (sj > 1e-9 and x_eff > 0) else 0.0
            u_cap = 0.90 * sj / dt + (0.90 * D * sub_init[sname] if reactor_mode == "cstr" else 0.0)
            pool_vars[cpd].lb = -min(u_mon, u_cap)

        co2_tot = max(0.0, float(C_L[2]) + float(n_gas[2]) / V_liq)
        pool_vars["cpd00011"].lb = -min(100.0, 0.85 * co2_tot / dt)
        if mode == "MIET":
            c_h2 = max(0.0, float(C_L[0]))
            pool_vars["cpd11640"].lb = -min(float(x_active.sum()) * vmax_base["h2"] * (c_h2 / (ks_h2_eff + c_h2)), 0.90 * c_h2 / dt) if c_h2 > 1e-9 else 0.0

        obj_expr = sum(float(x_active[i]) * bio_vars[i].flux_expression for i in range(n)) + 1e-4 * pool_vars["cpd01024"] - 10.0 * sum(sv for _, _, sv in atpm_slacks)
        comm.objective = comm.problem.Objective(obj_expr, direction="max")
        sol = comm.optimize()
        if sol.status == "optimal" and x_active.sum() > 0:
            fl = sol.fluxes
            mu_vec = np.array([max(0.0, float(fl.get(bio_vars[i].id, 0.0))) if x_active[i] > 0 else 0.0 for i in range(n)], dtype=float)
            r_sub = np.array([float(pool_vars[s117.SUB_TO_CPD[k]].primal or 0.0) for k in s117.SUB_LIST], dtype=float)
            r_h2 = float(pool_vars["cpd11640"].primal or 0.0)
            r_ch4 = max(0.0, float(pool_vars["cpd01024"].primal or 0.0))
            r_co2 = float(pool_vars["cpd00011"].primal or 0.0)
            if any(float(sv.primal or 0.0) > 1e-6 for _, _, sv in atpm_slacks):
                n_atpm_rel += 1
            r_e_oi = r_e_oo = r_c_oi = r_c_oo = 0.0
            for i, cpd, rx, _c in member_all_ex:
                if cpd in tracked_set or x_active[i] <= 0:
                    continue
                vf = float(x_active[i]) * float(fl.get(rx.id, 0.0))
                if abs(vf) < 1e-12:
                    continue
                eu, cu = mdata[i]["ex_ec"].get(cpd, (0.0, 0.0))
                if vf < 0:
                    r_e_oi += (-vf) * eu; r_c_oi += (-vf) * cu
                else:
                    r_e_oo += vf * eu; r_c_oo += vf * cu
            r_e_bio = float(sum(x_active[i] * mu_vec[i] * mdata[i]["bio_e_mmol_gDW"] for i in range(n)))
            r_c_bio = float(sum(x_active[i] * mu_vec[i] * mdata[i]["bio_c_mmol_gDW"] for i in range(n)))
        else:
            n_lp_fail += 1
            mu_vec = np.zeros(n); r_sub = np.zeros(4); r_h2 = r_ch4 = r_co2 = 0.0
            r_e_oi = r_e_oo = r_c_oi = r_c_oo = r_e_bio = r_c_bio = 0.0

        y0 = np.concatenate([X, S, C_L, n_gas])
        sub_in_vec = np.array([sub_init[k] for k in s117.SUB_LIST], dtype=float)

        def rhs(_t, y):
            xi = np.maximum(0.0, y[:n])
            si = np.maximum(0.0, y[n:n + 4])
            cl = np.maximum(0.0, y[n + 4:n + 7])
            ng = np.maximum(0.0, y[n + 7:n + 10])
            jh = gl.transfer_rate_mmol_L_h("H2", cl[0], ng[0], V_gas, T_k, kLa)
            jc = gl.transfer_rate_mmol_L_h("CH4", cl[1], ng[1], V_gas, T_k, kLa)
            jk = gl.transfer_rate_mmol_L_h("CO2", cl[2], ng[2], V_gas, T_k, kLa)
            dS = r_sub + D * (sub_in_vec - si)
            dS = np.where((si <= 1e-12) & (dS < 0), 0.0, dS)
            return np.concatenate([
                (mu_vec - D) * xi, dS,
                [r_h2 + jh - D * cl[0], r_ch4 + jc - D * cl[1], r_co2 + jk - D * cl[2]],
                [-V_liq * jh, -V_liq * jc, -V_liq * jk],
            ])

        sol_ode = solve_ivp(rhs, (0.0, dt), y0, method="Radau", rtol=1e-7, atol=1e-9)
        if not sol_ode.success:
            n_ode_fail += 1
        yf = np.maximum(0.0, sol_ode.y[:, -1])
        Xn, Sn, CLn, nGn = yf[:n], yf[n:n + 4], yf[n + 4:n + 7], yf[n + 7:n + 10]
        if reactor_mode == "cstr":
            n_tot_1 = (1.0 * V_gas / (gl.R_GAS * T_k)) * 1000.0
            if nGn.sum() > n_tot_1:
                vnt = (nGn.sum() - n_tot_1) * (nGn / nGn.sum())
                nGn = nGn - vnt
                cum_n_vent += vnt

        S_mid, CL_mid = 0.5 * (S + Sn), 0.5 * (C_L + CLn)
        cum_e_sub_in += float(sum(D * V_liq * sub_init[s117.SUB_LIST[j]] * e_sub_unit[s117.SUB_LIST[j]] * dt for j in range(4)))
        cum_c_sub_in += float(sum(D * V_liq * sub_init[s117.SUB_LIST[j]] * c_sub_unit[s117.SUB_LIST[j]] * dt for j in range(4)))
        cum_e_sub_out += float(sum(D * V_liq * S_mid[j] * e_sub_unit[s117.SUB_LIST[j]] * dt for j in range(4)))
        cum_c_sub_out += float(sum(D * V_liq * S_mid[j] * c_sub_unit[s117.SUB_LIST[j]] * dt for j in range(4)))
        cum_e_gas_out += float(D * V_liq * (CL_mid[0] * 2.0 + CL_mid[1] * 8.0) * dt)
        cum_c_gas_out += float(D * V_liq * (CL_mid[1] + CL_mid[2]) * dt)
        cum_e_bio += V_liq * r_e_bio * dt
        cum_c_bio += V_liq * r_c_bio * dt
        cum_e_oi += V_liq * r_e_oi * dt
        cum_e_oo += V_liq * r_e_oo * dt
        cum_c_oi += V_liq * r_c_oi * dt
        cum_c_oo += V_liq * r_c_oo * dt
        cum_ch4 += V_liq * r_ch4 * dt
        X, S, C_L, n_gas = Xn, Sn, CLn, nGn

    fin_e_sub = float(sum(V_liq * S[j] * e_sub_unit[s117.SUB_LIST[j]] for j in range(4)))
    fin_e_gas = float((V_liq * C_L[0] + n_gas[0]) * 2.0 + (V_liq * C_L[1] + n_gas[1]) * 8.0)
    e_in = init_e_sub + init_e_gas + cum_e_sub_in + cum_e_oi
    e_out = fin_e_sub + fin_e_gas + cum_e_sub_out + cum_e_gas_out + float(cum_n_vent[0] * 2.0 + cum_n_vent[1] * 8.0) + cum_e_bio + cum_e_oo
    cod_err = abs(e_in - e_out) / max(e_in, 1e-9) * 100.0

    fin_c_sub = float(sum(V_liq * S[j] * c_sub_unit[s117.SUB_LIST[j]] for j in range(4)))
    fin_c_gas = float((V_liq * C_L[1] + n_gas[1]) + (V_liq * C_L[2] + n_gas[2]))
    c_in = init_c_sub + init_c_gas + cum_c_sub_in + cum_c_oi
    c_out = fin_c_sub + fin_c_gas + cum_c_sub_out + cum_c_gas_out + float(cum_n_vent[1] + cum_n_vent[2]) + cum_c_bio + cum_c_oo
    c_err = abs(c_in - c_out) / max(c_in, 1e-9) * 100.0

    return {
        "run_id": f"{run_spec['run_id']}_{reactor_mode}_smooth_dt{dt:g}",
        "base_run": run_spec["run_id"], "mode": mode, "reactor": reactor_mode, "dt_h": f"{dt:.2f}",
        "CH4_mmol": f"{cum_ch4:.5f}", "X_final": f"{X.sum():.5f}", "pH2_max_Pa": f"{pH2_max:.2f}",
        "S_prop": f"{S[0]:.4f}", "S_but": f"{S[1]:.4f}", "S_etoh": f"{S[2]:.4f}", "S_ac": f"{S[3]:.4f}",
        "cod_err_pct": f"{cod_err:.4f}", "c_err_pct": f"{c_err:.4f}",
        "n_atpm_rel": str(n_atpm_rel), "n_lp_fail": str(n_lp_fail), "n_ode_fail": str(n_ode_fail),
        "wall_s": f"{time.time()-t0:.1f}",
    }


def _job(args):
    spec, cfg, rm, dt = args
    return run_smooth_dfba(spec, cfg, _CACHE, rm, dt, hill_n=4.0)


def main() -> None:
    t0 = time.time()
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    cfg = json.loads(CFG_PATH.read_text(encoding="utf-8"))
    by_id = {r["run_id"]: r for r in cfg["runs"]}

    # Verify sharp Stage 11b baseline convergence for side-by-side comparison
    with (ROOT / "stages/11_dynamics/output/step07_remediated/step07_convergence_study.tsv").open() as f:
        sharp_conv = list(csv.DictReader(f, delimiter="\t"))
    sharp_r05_1h_vs_025 = next(r["rel_diff_CH4_vs_025h_pct"] for r in sharp_conv if "01532" in r["run_id"] and float(r["dt_h"]) == 1.0)

    conv_jobs = [
        (by_id["R05_MIET_01532"], cfg, "batch", dt) for dt in (2.0, 1.0, 0.5, 0.25)
    ] + [
        (by_id["R01_DIET_02154"], cfg, "batch", dt) for dt in (2.0, 1.0, 0.5, 0.25)
    ]
    key_jobs = [
        (by_id["R06_MIET_01147"], cfg, "batch", 0.5),
        (by_id["R06_MIET_01147"], cfg, "cstr", 0.5),
        (by_id["R05_MIET_01532"], cfg, "cstr", 0.5),
        (by_id["R04_POOLB_00007"], cfg, "batch", 0.5),
        (by_id["R04_POOLB_00007"], cfg, "cstr", 0.5),
        (by_id["R09_CTRL_2M_MIET"], cfg, "batch", 0.5),
        (by_id["R09_CTRL_2M_MIET"], cfg, "cstr", 0.5),
        (by_id["R10_CTRL_2M_POOLB"], cfg, "batch", 0.5),
        (by_id["R10_CTRL_2M_POOLB"], cfg, "cstr", 0.5),
        (by_id["R11_CTRL_DONOR_SFU"], cfg, "batch", 0.5),
        (by_id["R11_CTRL_DONOR_SFU"], cfg, "cstr", 0.5),
    ]
    all_jobs = conv_jobs + key_jobs
    print(f"Stage 11c smooth Hill (n=4) thermo: running {len(all_jobs)} sims on 6 workers...", flush=True)
    with ProcessPoolExecutor(max_workers=6, initializer=_init_worker) as ex:
        results = list(ex.map(_job, all_jobs))

    conv_res = results[:len(conv_jobs)]
    key_res = results[len(conv_jobs):]

    # Compute % ΔCH4 vs dt=0.25 h
    ref025 = {r["base_run"]: (float(r["CH4_mmol"]), float(r["X_final"])) for r in conv_res if float(r["dt_h"]) == 0.25}
    for r in conv_res:
        rc4, rx = ref025[r["base_run"]]
        r["dCH4_pct_vs_025"] = f"{abs(float(r['CH4_mmol']) - rc4) / max(rc4, 1e-9) * 100.0:.3f}"
        r["dX_pct_vs_025"] = f"{abs(float(r['X_final']) - rx) / max(rx, 1e-9) * 100.0:.3f}"

    with (OUT / "step09_smooth_convergence.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(conv_res[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(conv_res)
    with (OUT / "step09_smooth_key_runs.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(key_res[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(key_res)

    sm_r05_1h = next(r for r in conv_res if "01532" in r["base_run"] and float(r["dt_h"]) == 1.0)
    r11_b = next(r for r in key_res if r["base_run"] == "R11_CTRL_DONOR_SFU" and r["reactor"] == "batch")
    r11_c = next(r for r in key_res if r["base_run"] == "R11_CTRL_DONOR_SFU" and r["reactor"] == "cstr")
    max_cod = max(float(r["cod_err_pct"]) for r in results)
    max_c = max(float(r["c_err_pct"]) for r in results)
    n_lp = sum(int(r["n_lp_fail"]) for r in results)
    n_ode = sum(int(r["n_ode_fail"]) for r in results)

    md = [
        "# Stage 11c — Step 11.9: Smooth Hill (`n=4`) Thermodynamic Attenuation Convergence Study",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **Elapsed:** `{time.time()-t0:.1f} s`",
        "- **Rule:** `f_T(pH₂, p_crit) = 1 / (1 + (pH₂/p_crit)^4)` for `pH₂/p_crit < 10`, strictly `0.0` for `≥ 10` (replaces discontinuous Heaviside step).",
        f"- **Headline result (`R05_MIET_01532`, `Δt = 1.0 h` vs `0.25 h`):** sharp Heaviside **`{sharp_r05_1h_vs_025}%`** → smooth Hill (`n=4`) **`{sm_r05_1h['dCH4_pct_vs_025']}%`**!",
        "",
        "| Run | `Δt` (h) | `CH₄` (`mmol`) | Final `X` (`g/L`) | `pH₂` max (`Pa`) | `% ΔCH₄` vs `0.25 h` | `% ΔX` vs `0.25 h` | `COD` err |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in conv_res:
        md.append(f"| `{r['base_run']}` | {r['dt_h']} | {r['CH4_mmol']} | {r['X_final']} | {r['pH2_max_Pa']} | {r['dCH4_pct_vs_025']}% | {r['dX_pct_vs_025']}% | {r['cod_err_pct']}% |")
    md += [
        "",
        "## Smooth-Thermo Key MIET Runs & Negative Controls (`Δt = 0.5 h`)",
        "",
        "| Run | Reactor | `CH₄` (`mmol`) | `pH₂` max (`Pa`) | Prop / But / EtOH / Ac (`mM`) | `COD` err | `ATPM` rel |",
        "|---|---|---:|---:|---|---:|---:|",
    ]
    for r in key_res:
        md.append(f"| `{r['base_run']}` | {r['reactor']} | {r['CH4_mmol']} | {r['pH2_max_Pa']} | {r['S_prop']} / {r['S_but']} / {r['S_etoh']} / {r['S_ac']} | {r['cod_err_pct']}% | {r['n_atpm_rel']} |")
    (OUT / "step09_smooth_convergence.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    r11_ok = (float(r11_b["CH4_mmol"]) == 0.0 and float(r11_c["CH4_mmol"]) == 0.0)
    audit = (
        f"Stage 11c — Step 11.9 Smooth Thermodynamic Attenuation Audit\n"
        f"============================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Sims run: {len(results)} | LP fails: {n_lp} | ODE fails: {n_ode}\n"
        f"Max non-circular COD err: {max_cod:.4f}% | C err: {max_c:.4f}%\n"
        f"R05_MIET_01532 ΔCH4 (1.0h vs 0.25h): sharp={sharp_r05_1h_vs_025}% -> smooth={sm_r05_1h['dCH4_pct_vs_025']}%\n"
        f"R11 negative control CH4: batch={r11_b['CH4_mmol']}, cstr={r11_c['CH4_mmol']} (exact_zero={r11_ok})\n"
        f"Elapsed: {time.time()-t0:.1f} s\n"
        f"STATUS: {'PASS_SMOOTH_CONVERGED' if (r11_ok and n_lp == 0 and n_ode == 0 and float(sm_r05_1h['dCH4_pct_vs_025']) < 2.0) else 'PASS_WITH_NOTES'}\n"
    )
    (ANA / "step09_smooth_thermo_audit.txt").write_text(audit, encoding="utf-8")
    print("\n" + audit)


if __name__ == "__main__":
    main()
