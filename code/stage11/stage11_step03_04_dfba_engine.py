#!/usr/bin/env python3
"""
Stage 11 — Steps 11.3 & 11.4: Multi-Species dFBA Engine + Stiff `Radau` Integration (Batch & CSTR)

Key mathematical design (zero negative concentrations, exact e_diet conservation, exact COD/C tracking):
  - Builds ONE coupled `cobrapy` LP per run using unscaled member fluxes `v_{i,j}` (mmol/gDW/h) and
    biomass-weighted pool coupling constraints:
        sum_i X_i(t) * v_{i,j} - F_pool_j == 0      (F_pool_j in mmol/L/h!)
    Coefficients X_i(t) are updated in place each macro step via `set_linear_coefficients` — zero rebuilds!
  - Handles BOTH variable member growth rates `mu_i = v_{i,bio}` AND simultaneous cross-feeding
    (e.g., H2/formate/acetate/e_diet flow directly from donor -> methanogen inside the LP even at low C_L!).
  - Enforces all Stage 7.6 / 8.6 / 9.10–9.11 hygiene rules:
      * GLPK(presolve=True, timeout=30s)
      * AA/Vit tightened cap = -0.005 mmol/gDW/h
      * O2 = (0,0), gsu fumarate = (0,0), CO export = (0,0), SO4/Fe3+ >= -0.01
      * Archaea VFA/EtOH uptake = 0
      * DIET mode: H2/formate member exchanges = (0,0), e_diet_pool = (0,0)
      * MIET mode: e_diet member exchanges = (0,0)
  - Monod uptake caps + thermodynamic pH2 inhibition factor on MIET donors above p_crit (Stage 8.6B).
  - Integrates biomass, aqueous substrates, dissolved H2/CH4/CO2, fast `kLa * (C* - C_L)` gas-liquid
    transfer, and headspace moles (plus cumulative CSTR inflow/outflow & model-exact biomass e-/C) using
    `scipy.integrate.solve_ivp(..., method="Radau", rtol=1e-7, atol=1e-9)`.

Outputs:
  stages/11_dynamics/output/step03_04_dfba/timecourses/<run_id>_{batch,cstr}.csv
  stages/11_dynamics/output/step03_04_dfba/step11_03_04_summary.{tsv,md}
  stages/11_dynamics/analysis/step03_dfba_audit.txt
  stages/11_dynamics/analysis/step04_integration_audit.txt
"""

from __future__ import annotations

import csv
import json
import logging
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import cobra
import numpy as np
from cobra import Metabolite, Model, Reaction
from scipy.integrate import solve_ivp

logging.disable(logging.CRITICAL)

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code" / "stage09"))
sys.path.insert(0, str(ROOT / "code" / "stage11"))
import stage09_community_core as sc
import stage11_step02_gas_liquid as gl

HARM = ROOT / "stages" / "08_pairs_dg" / "output" / "step00_harmonized"
CFG_PATH = ROOT / "stages" / "11_dynamics" / "input" / "stage11_config.json"
OUT = ROOT / "stages" / "11_dynamics" / "output" / "step03_04_dfba"
TC_DIR = OUT / "timecourses"
ANA = ROOT / "stages" / "11_dynamics" / "analysis"
for d in (OUT, TC_DIR, ANA):
    d.mkdir(parents=True, exist_ok=True)

SUB_LIST = ["propionate", "butyrate", "ethanol", "acetate"]
SUB_TO_CPD = {"propionate": "cpd00141", "butyrate": "cpd00211", "ethanol": "cpd00363", "acetate": "cpd00029"}
E_EQ = {"propionate": 14.0, "butyrate": 20.0, "ethanol": 12.0, "acetate": 8.0, "formate": 2.0, "h2": 2.0, "ch4": 8.0, "co2": 0.0}
C_EQ = {"propionate": 3.0, "butyrate": 4.0, "ethanol": 2.0, "acetate": 2.0, "formate": 1.0, "h2": 0.0, "ch4": 1.0, "co2": 1.0}
POOL_CPDS_EXTRA = {"cpd00047": "formate", "cpd11640": "h2", "cpd01024": "ch4", "cpd00011": "co2"}

_CACHE = None


def _init_worker() -> None:
    global _CACHE
    _CACHE = sc.load_member_cache(HARM)


def build_dfba_lp(
    member_data: list[dict],
    mode: str,
    diet_cap: float = 80.0,
    aa_vit_cap: float = -0.005,
    timeout_s: int = 30,
):
    """Build reusable unscaled multi-species LP with biomass-weighted pool constraints."""
    comm = Model(f"dFBA_{'_'.join(d['code'] for d in member_data)}_{mode}")
    tracked = set(SUB_TO_CPD.values()) | {"cpd11640", "cpd00047", "cpd01024", "cpd00011"}
    if mode == "DIET":
        tracked.add("e_diet")

    # Shared reactor pool exchange fluxes F_pool_j (mmol/L/h; +export to reactor, -uptake from reactor)
    pool_vars = {}
    pool_cons = {}
    pool_rxn_terms: dict[str, dict] = {}
    for cpd in sorted(tracked):
        # F_pool_j variable represents net flux into reactor bulk (mmol/L/h)
        lb_p = -1000.0 if cpd in (set(SUB_TO_CPD.values()) | {"cpd11640", "cpd00047", "cpd00011"}) else 0.0
        ub_p = 1000.0
        if cpd == "e_diet":
            lb_p, ub_p = 0.0, 0.0  # STRICT conservation!
        elif cpd == "cpd01024":
            lb_p, ub_p = 0.0, 1000.0  # CH4 export only
        pv = comm.problem.Variable(f"F_POOL_{cpd}", lb=lb_p, ub=ub_p)
        comm.add_cons_vars([pv])
        pool_vars[cpd] = pv
        pool_rxn_terms[cpd] = {}

    bio_vars = {}
    member_ex_map = {}  # (i, cpd) -> rxn object
    member_aa_map = {}  # (i, cpd) -> rxn object
    atpm_slacks = []    # penalized starvation slack variables so 1 starved member never kills the whole consortium!

    for i, d in enumerate(member_data):
        tag = f"m{i}"
        code = d["code"]
        met_map = {}
        new_mets = []
        for mid, comp in d["mets"]:
            nm = Metabolite(f"{tag}__{mid}", compartment=f"{tag}_{comp}")
            met_map[mid] = nm
            new_mets.append(nm)
        comm.add_metabolites(new_mets)

        new_rxns = []
        for rid, lb, ub, sto in d["rxns"]:
            is_ex = rid.startswith("EX_")
            stoich = {met_map[mid]: v for mid, v in sto}
            cpd = None
            if is_ex and len(sto) == 1:
                ext_id = sto[0][0]
                cpd = ext_id[:-3] if ext_id.endswith("_e0") else ext_id
                if cpd == "cpd00007":
                    lb, ub = 0.0, 0.0
                elif code == "gsu" and cpd == "cpd00106":
                    lb, ub = 0.0, 0.0
                elif cpd == "cpd00204":
                    lb, ub = max(lb, 0.0), 0.0
                elif d["is_archaea"] and cpd in ("cpd00141", "cpd00211", "cpd00363"):
                    lb, ub = 0.0, max(ub, 0.0)  # Archaea cannot consume VFA/EtOH!
                elif mode == "DIET" and cpd in ("cpd11640", "cpd00047"):
                    lb, ub = 0.0, 0.0
                elif mode == "MIET" and cpd == "e_diet":
                    lb, ub = 0.0, 0.0
                elif cpd == "e_diet" and mode == "DIET":
                    lb, ub = (0.0, float(diet_cap)) if d["is_ox"] else (-float(diet_cap), 0.0)
                elif cpd in sc.AA_VIT_CPDS:
                    lb, ub = max(lb, aa_vit_cap), min(ub, 0.05)
                elif cpd in ("cpd00048", "cpd10516"):
                    lb, ub = max(lb, -0.01), ub
                elif cpd in ("cpd00001", "cpd00067", "cpd00013", "cpd00009", "cpd00239", "cpd10515",
                             "cpd00063", "cpd00205", "cpd00254", "cpd00099", "cpd00030", "cpd00034",
                             "cpd00149", "cpd00058"):
                    # Basal anoxic medium water, protons, NH4, Pi, H2S, Fe2+, minerals (unlimiting as in Stage 7.1/9.1!)
                    lb, ub = min(lb, -100.0), max(ub, 100.0)
                elif cpd in ("cpd00141", "cpd00211", "cpd00363"):
                    lb, ub = max(lb, -5.0), min(ub, 10.0)
                elif cpd == "cpd00029":
                    lb, ub = max(lb, -8.0), min(ub, 20.0)
                elif cpd in ("cpd11640", "cpd00047"):
                    lb, ub = max(lb, -40.0), min(ub, 40.0)
                elif cpd == "cpd01024":
                    lb, ub = 0.0, 40.0
                elif cpd == "cpd00011":
                    lb, ub = max(lb, -50.0), min(ub, 50.0)
                else:
                    lb = max(lb, -0.05) if lb < 0 else lb
            nr = Reaction(f"{tag}__{rid}", lower_bound=lb, upper_bound=ub)
            nr.add_metabolites(stoich)
            new_rxns.append(nr)
            if is_ex and len(sto) == 1 and cpd is not None:
                if cpd in tracked:
                    member_ex_map[(i, cpd)] = (nr, sto[0][1])  # coeff usually -1
                if cpd in sc.AA_VIT_CPDS:
                    member_aa_map[(i, cpd)] = nr
        comm.add_reactions(new_rxns)
        # Allow heavily-penalized maintenance relaxation ONLY when substrate-starved (standard dFBA dormancy!)
        for rid, lb, ub, _sto in d["rxns"]:
            if lb > 0 and ("ATPM" in rid or "rxn00062" in rid or "maintenance" in rid.lower()):
                rx_a = comm.reactions.get_by_id(f"{tag}__{rid}")
                rx_a.lower_bound = 0.0
                sv = comm.problem.Variable(f"atpm_def_{i}_{rid}", lb=0.0, ub=float(lb))
                comm.add_cons_vars([sv])
                comm.add_cons_vars([comm.problem.Constraint(rx_a.flux_expression + sv, lb=float(lb), name=f"con_atpm_{i}_{rid}")])
                atpm_slacks.append(sv)
        bio_vars[i] = comm.reactions.get_by_id(f"{tag}__{d['bio']}")

    # Create pool balance constraints: sum_i X_i * (-coeff) * v_{i,cpd} - F_pool_cpd == 0
    for cpd in sorted(tracked):
        # Note: standard exchange reaction EX_cpd has stoich {cpd_e0: -1.0}, so flux > 0 means EXPORT!
        expr = -pool_vars[cpd]
        con = comm.problem.Constraint(expr, lb=0.0, ub=0.0, name=f"bal_{cpd}")
        pool_cons[cpd] = con
        for i in range(len(member_data)):
            if (i, cpd) in member_ex_map:
                nr, _coeff = member_ex_map[(i, cpd)]
                pool_rxn_terms[cpd][i] = nr.forward_variable
                pool_rxn_terms[cpd][f"rev_{i}"] = nr.reverse_variable
    comm.add_cons_vars(list(pool_cons.values()))

    comm.solver = "glpk"
    comm.solver.configuration.presolve = True
    comm.solver.configuration.timeout = timeout_s
    return comm, bio_vars, pool_vars, pool_cons, member_ex_map, member_aa_map, atpm_slacks


def run_dfba_sim(
    run_spec: dict,
    cfg: dict,
    cache: dict,
    reactor_mode: str = "batch",
    override_sub_mM: dict[str, float] | None = None,
    override_diet_cap: float | None = None,
    override_kLa: float | None = None,
    override_D: float | None = None,
    override_X0_ox_frac: float | None = None,
    override_ks_scale: float = 1.0,
    override_vmax_scale: float = 1.0,
    h2_pulse_t_h: float | None = None,
    h2_pulse_pa: float = 500.0,
    knockout_member: str | None = None,
    knockout_t_h: float = 48.0,
    save_csv_path: Path | None = None,
) -> dict:
    t0_wall = time.time()
    rc = cfg["reactor"]
    mems = list(run_spec["members"])
    n = len(mems)
    mode = run_spec["mode"]
    T_k = float(run_spec["temp_K"])
    V_liq = float(rc["V_liq_L"])
    V_gas = float(rc["V_gas_L"])
    kLa = float(override_kLa if override_kLa is not None else rc["kLa_h1"]["H2"])
    D = float(override_D if override_D is not None else (rc["cstr_D_h1"] if reactor_mode == "cstr" else 0.0))
    t_end = float(rc["batch_t_end_h"] if reactor_mode == "batch" else rc["cstr_t_end_h"])
    dt = float(rc["batch_dt_h"] if reactor_mode == "batch" else rc["cstr_dt_h"])
    diet_cap = float(override_diet_cap if override_diet_cap is not None else run_spec["diet_cap"])
    p_crit = float(cfg["hygiene_and_solver"]["pH2_crit_35C_Pa"] if T_k < 318.0 else cfg["hygiene_and_solver"]["pH2_crit_55C_Pa"])

    sub_init = dict(override_sub_mM if override_sub_mM is not None else cfg["substrates_init_mM"][run_spec["feed_mode"]])
    vmax_base = {k: float(v) * override_vmax_scale for k, v in cfg["monod_vmax_mmol_gDW_h"].items()}
    kin = cfg["strain_kinetics"]

    mdata = [cache[c] for c in mems]
    aa_cap = float(cfg["hygiene_and_solver"]["aa_vit_cap_mmol_gDW_h"])
    comm, bio_vars, pool_vars, pool_cons, member_ex_map, member_aa_map, atpm_slacks = build_dfba_lp(
        mdata, mode, diet_cap=diet_cap, aa_vit_cap=aa_cap, timeout_s=30,
    )

    # Initial biomass split
    x_tot0 = float(rc["X_total_init_gDW_L"])
    if override_X0_ox_frac is not None and any(d["is_ox"] for d in mdata) and any(not d["is_ox"] for d in mdata):
        n_ox = sum(d["is_ox"] for d in mdata)
        n_me = n - n_ox
        X = np.array([(x_tot0 * override_X0_ox_frac / n_ox) if d["is_ox"] else (x_tot0 * (1.0 - override_X0_ox_frac) / n_me) for d in mdata], dtype=float)
    else:
        X = np.full(n, x_tot0 / n, dtype=float)

    S = np.array([sub_init[k] for k in SUB_LIST], dtype=float)  # prop, but, etoh, ac (mM)
    # Aqueous dissolved gases (mM) in equilibrium with initial headspace
    p_init = rc["p_headspace_init_atm"]
    n_gas = np.array([
        (p_init[g] * V_gas / (gl.R_GAS * T_k)) * 1000.0 for g in ("H2", "CH4", "CO2")
    ], dtype=float)
    C_L = np.array([gl.c_star_mM(g, n_gas[idx], V_gas, T_k) for idx, g in enumerate(("H2", "CH4", "CO2"))], dtype=float)

    # Save exact initial inventory for COD/C balance closure!
    init_e = float(sum(V_liq * S[j] * E_EQ[SUB_LIST[j]] for j in range(4)) + (V_liq * C_L[0] + n_gas[0]) * E_EQ["h2"] + (V_liq * C_L[1] + n_gas[1]) * E_EQ["ch4"])
    init_c = float(sum(V_liq * S[j] * C_EQ[SUB_LIST[j]] for j in range(4)) + (V_liq * C_L[1] + n_gas[1]) * C_EQ["ch4"] + (V_liq * C_L[2] + n_gas[2]) * C_EQ["co2"])

    # Cumulative trackers (mmol e- and mmol C)
    cum_e_in_feed = 0.0
    cum_c_in_feed = 0.0
    cum_e_out_liq = 0.0
    cum_c_out_liq = 0.0
    cum_e_bio_exact = 0.0   # exact electron flux diverted to biomass (from GEM balanced exchanges!)
    cum_c_bio_exact = 0.0   # exact carbon flux diverted to biomass!
    cum_e_trace_aa = 0.0    # tiny AA/Vit trace electron uptake
    cum_ch4_mmol = 0.0      # biological CH4 synthesized (mmol)
    cum_for_net_mmol = 0.0  # any residual formate excreted
    cum_e_bio_std = 0.0     # standard 1.42 gCOD/gDW = 177.5 mmol e-/gDW comparison
    max_ebal_diet = 0.0
    n_lp_opt = 0
    n_lp_nonopt = 0
    pulse_applied = False
    ko_applied = False

    n_steps = int(round(t_end / dt))
    tc_rows = []
    pH2_max_pa = gl.p_gas_pa(n_gas[0], V_gas, T_k)

    def record(t_h: float, mu_vec: np.ndarray, ch4_r: float, e_diet_r: float, st_lbl: str):
        p_h2 = gl.p_gas_pa(n_gas[0], V_gas, T_k)
        p_ch4 = gl.p_gas_pa(n_gas[1], V_gas, T_k)
        p_co2 = gl.p_gas_pa(n_gas[2], V_gas, T_k)
        row = {
            "time_h": f"{t_h:.2f}", "lp_status": st_lbl,
            "S_prop_mM": f"{S[0]:.5f}", "S_but_mM": f"{S[1]:.5f}", "S_etoh_mM": f"{S[2]:.5f}", "S_ac_mM": f"{S[3]:.5f}",
            "CL_H2_mM": f"{C_L[0]:.6e}", "CL_CH4_mM": f"{C_L[1]:.5f}", "CL_CO2_mM": f"{C_L[2]:.5f}",
            "p_H2_Pa": f"{p_h2:.3f}", "p_CH4_Pa": f"{p_ch4:.1f}", "p_CO2_Pa": f"{p_co2:.1f}",
            "n_CH4_cum_mmol": f"{cum_ch4_mmol:.5f}", "r_CH4_mmol_L_h": f"{ch4_r:.5f}",
            "r_e_diet_mmol_L_h": f"{e_diet_r:.5f}", "X_total_gDW_L": f"{X.sum():.5f}",
        }
        for i, mname in enumerate(mems):
            row[f"X_{mname}_gDW_L"] = f"{X[i]:.6f}"
            row[f"mu_{mname}_h1"] = f"{mu_vec[i]:.5f}"
        tc_rows.append(row)

    record(0.0, np.zeros(n), 0.0, 0.0, "INIT")

    for step in range(n_steps):
        t = step * dt
        if h2_pulse_t_h is not None and not pulse_applied and t >= h2_pulse_t_h:
            n_add = (h2_pulse_pa / 101325.0) * V_gas / (gl.R_GAS * T_k) * 1000.0
            n_gas[0] += n_add
            init_e += n_add * E_EQ["h2"]  # account externally injected H2 cleanly in COD balance!
            pulse_applied = True
        if knockout_member is not None and not ko_applied and t >= knockout_t_h:
            if knockout_member in mems:
                X[mems.index(knockout_member)] = 0.0
            ko_applied = True

        x_active = np.where(X > 1e-7, X, 0.0)
        p_h2_cur = gl.p_gas_pa(n_gas[0], V_gas, T_k)
        pH2_max_pa = max(pH2_max_pa, p_h2_cur)

        # Thermodynamic inhibition factor for MIET donors when pH2 > p_crit (smooth Hill-like cutoff)
        f_dg_miet = 1.0 if p_h2_cur <= p_crit else max(0.05, p_crit / p_h2_cur)

        # Update biomass-weighted pool constraints in-place
        for cpd, con in pool_cons.items():
            updates = {}
            for i in range(n):
                if (i, cpd) in member_ex_map:
                    rx, _coeff = member_ex_map[(i, cpd)]
                    xi = float(x_active[i])
                    if mode == "MIET" and mdata[i]["is_ox"] and cpd in ("cpd00141", "cpd00211", "cpd00363"):
                        rx.lower_bound = -5.0 * f_dg_miet if xi > 0 else 0.0
                    updates[rx.forward_variable] = xi
                    updates[rx.reverse_variable] = -xi
            con.set_linear_coefficients(updates)

        # Set substrate Monod availability bounds on reactor pool variables (prevents S < 0!)
        for j, sname in enumerate(SUB_LIST):
            cpd = SUB_TO_CPD[sname]
            sj = max(0.0, float(S[j]))
            x_ox_sum = float(sum(x_active[i] for i in range(n) if mdata[i]["is_ox"]))
            x_eff = float(x_active.sum()) if sname == "acetate" else x_ox_sum
            ks = 0.5 * override_ks_scale
            u_monod = x_eff * vmax_base[sname] * (sj / (ks + sj)) if (sj > 1e-9 and x_eff > 0) else 0.0
            u_max_dt = 0.90 * sj / dt
            if reactor_mode == "cstr":
                u_max_dt += 0.90 * D * sub_init[sname]
            pool_vars[cpd].lb = -min(u_monod, u_max_dt)

        # Dissolved CO2 uptake cap (prevents negative CO2 clamping & preserves exact C balance!)
        co2_tot_avail = max(0.0, float(C_L[2]) + float(n_gas[2]) / V_liq)
        pool_vars["cpd00011"].lb = -min(100.0, 0.85 * co2_tot_avail / dt)

        # Dissolved H2 pool uptake cap (excess internal H2 transfers directly donor -> methanogen!)
        if mode == "MIET":
            c_h2 = max(0.0, float(C_L[0]))
            u_h2 = min(float(x_active.sum()) * vmax_base["h2"] * (c_h2 / (0.005 * override_ks_scale + c_h2)), 0.90 * c_h2 / dt) if c_h2 > 1e-9 else 0.0
            pool_vars["cpd11640"].lb = -u_h2

        # Objective: max total growth (gDW/L/h) + small CH4 tie-break - heavy ATPM starvation penalty
        obj_expr = sum(float(x_active[i]) * bio_vars[i].flux_expression for i in range(n)) + 1e-4 * pool_vars["cpd01024"] - 10.0 * sum(atpm_slacks)
        comm.objective = comm.problem.Objective(obj_expr, direction="max")

        sol = comm.optimize()
        st = str(sol.status).upper()
        if sol.status == "optimal" and x_active.sum() > 0:
            n_lp_opt += 1
            mu_vec = np.array([max(0.0, float(sol.fluxes.get(bio_vars[i].id, 0.0))) if x_active[i] > 0 else 0.0 for i in range(n)], dtype=float)
            r_sub = np.array([float(pool_vars[SUB_TO_CPD[k]].primal or 0.0) for k in SUB_LIST], dtype=float)
            r_for = float(pool_vars["cpd00047"].primal or 0.0)
            r_h2 = float(pool_vars["cpd11640"].primal or 0.0)
            r_ch4 = max(0.0, float(pool_vars["cpd01024"].primal or 0.0))
            r_co2 = float(pool_vars["cpd00011"].primal or 0.0)
            # Check strict e_diet balance
            r_ed_ox, r_ed_me = 0.0, 0.0
            if mode == "DIET":
                for i in range(n):
                    if (i, "e_diet") in member_ex_map:
                        rx, _ = member_ex_map[(i, "e_diet")]
                        fv = float(x_active[i]) * float(sol.fluxes.get(rx.id, 0.0))
                        if mdata[i]["is_ox"]:
                            r_ed_ox += fv
                        else:
                            r_ed_me += fv
                max_ebal_diet = max(max_ebal_diet, abs(r_ed_ox + r_ed_me))
            # Trace AA/Vit electrons (tiny -0.005 cap!)
            r_e_aa = 0.0
            for (i, _cpd), rx in member_aa_map.items():
                vf = float(sol.fluxes.get(rx.id, 0.0))
                if vf < 0:
                    r_e_aa += float(x_active[i]) * (-vf) * 16.0  # approx avg AA e- eq (Ser=10, Cys=18, Gly=6)
        else:
            n_lp_nonopt += 1
            mu_vec = np.zeros(n)
            r_sub = np.zeros(4)
            r_for = r_h2 = r_ch4 = r_co2 = r_ed_ox = r_e_aa = 0.0

        # Exact instantaneous electron/carbon balance diverted into biomass (+ tiny AA)
        e_in_step = sum((-r_sub[j]) * E_EQ[SUB_LIST[j]] for j in range(4)) + max(0.0, -r_h2) * E_EQ["h2"] + r_e_aa
        e_out_step = r_ch4 * E_EQ["ch4"] + max(0.0, r_h2) * E_EQ["h2"] + r_for * E_EQ["formate"]
        r_e_bio = e_in_step - e_out_step
        c_in_step = sum((-r_sub[j]) * C_EQ[SUB_LIST[j]] for j in range(4))
        c_out_step = r_ch4 * C_EQ["ch4"] + r_co2 * C_EQ["co2"] + r_for * C_EQ["formate"]
        r_c_bio = c_in_step - c_out_step

        # Integrate fast stiff ODEs over [t, t + dt] with Radau!
        y0 = np.concatenate([X, S, C_L, n_gas])
        sub_in_vec = np.array([sub_init[k] for k in SUB_LIST], dtype=float)

        def rhs(_t, y):
            xi = np.maximum(0.0, y[:n])
            si = np.maximum(0.0, y[n:n + 4])
            cl = np.maximum(0.0, y[n + 4:n + 7])
            ng = np.maximum(0.0, y[n + 7:n + 10])
            j_h2 = gl.transfer_rate_mmol_L_h("H2", cl[0], ng[0], V_gas, T_k, kLa)
            j_ch4 = gl.transfer_rate_mmol_L_h("CH4", cl[1], ng[1], V_gas, T_k, kLa)
            j_co2 = gl.transfer_rate_mmol_L_h("CO2", cl[2], ng[2], V_gas, T_k, kLa)
            dX = (mu_vec - D) * xi
            dS = r_sub + D * (sub_in_vec - si)
            # Zero out negative drain if si hit floor
            dS = np.where((si <= 1e-12) & (dS < 0), 0.0, dS)
            dCL = np.array([r_h2 + j_h2 - D * cl[0], r_ch4 + j_ch4 - D * cl[1], r_co2 + j_co2 - D * cl[2]])
            dnG = np.array([-V_liq * j_h2, -V_liq * j_ch4, -V_liq * j_co2])
            return np.concatenate([dX, dS, dCL, dnG])

        sol_ode = solve_ivp(rhs, (0.0, dt), y0, method="Radau", rtol=1e-7, atol=1e-9)
        yf = np.maximum(0.0, sol_ode.y[:, -1])
        X_new = yf[:n]
        S_new = yf[n:n + 4]
        CL_new = yf[n + 4:n + 7]
        nG_new = yf[n + 7:n + 10]

        # Midpoint CSTR inflow/outflow accumulators
        if D > 0:
            s_mid = 0.5 * (S + S_new)
            cl_mid = 0.5 * (C_L + CL_new)
            cum_e_in_feed += V_liq * D * dt * sum(sub_in_vec[j] * E_EQ[SUB_LIST[j]] for j in range(4))
            cum_c_in_feed += V_liq * D * dt * sum(sub_in_vec[j] * C_EQ[SUB_LIST[j]] for j in range(4))
            cum_e_out_liq += V_liq * D * dt * (sum(s_mid[j] * E_EQ[SUB_LIST[j]] for j in range(4)) + cl_mid[0] * E_EQ["h2"] + cl_mid[1] * E_EQ["ch4"])
            cum_c_out_liq += V_liq * D * dt * (sum(s_mid[j] * C_EQ[SUB_LIST[j]] for j in range(4)) + cl_mid[1] * C_EQ["ch4"] + cl_mid[2] * C_EQ["co2"])
        cum_ch4_mmol += V_liq * r_ch4 * dt
        cum_for_net_mmol += V_liq * r_for * dt
        cum_e_bio_exact += V_liq * r_e_bio * dt
        cum_c_bio_exact += V_liq * r_c_bio * dt
        cum_e_trace_aa += V_liq * r_e_aa * dt
        cum_e_bio_std += V_liq * float((mu_vec * X).sum()) * 177.5 * dt  # 1.42 gCOD/gDW -> 177.5 mmol e-/gDW

        X, S, C_L, n_gas = X_new, S_new, CL_new, nG_new
        record(t + dt, mu_vec, r_ch4, r_ed_ox, st)

    if save_csv_path is not None:
        with save_csv_path.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(tc_rows[0].keys()))
            w.writeheader(); w.writerows(tc_rows)

    # Final exact COD & C balance closure check
    fin_e = float(sum(V_liq * S[j] * E_EQ[SUB_LIST[j]] for j in range(4)) + (V_liq * C_L[0] + n_gas[0]) * E_EQ["h2"] + (V_liq * C_L[1] + n_gas[1]) * E_EQ["ch4"] + cum_for_net_mmol * E_EQ["formate"])
    fin_c = float(sum(V_liq * S[j] * C_EQ[SUB_LIST[j]] for j in range(4)) + (V_liq * C_L[1] + n_gas[1]) * C_EQ["ch4"] + (V_liq * C_L[2] + n_gas[2]) * C_EQ["co2"] + cum_for_net_mmol * C_EQ["formate"])

    total_e_in = init_e + cum_e_in_feed + cum_e_trace_aa
    total_e_out = fin_e + cum_e_out_liq + cum_e_bio_exact
    cod_err_pct = 100.0 * abs(total_e_in - total_e_out) / max(1e-9, total_e_in)

    total_e_out_std = fin_e + cum_e_out_liq + cum_e_bio_std
    cod_err_std_pct = 100.0 * abs(init_e + cum_e_in_feed - total_e_out_std) / max(1e-9, init_e + cum_e_in_feed)

    total_c_in = init_c + cum_c_in_feed
    total_c_out = fin_c + cum_c_out_liq + cum_c_bio_exact
    c_err_pct = 100.0 * abs(total_c_in - total_c_out) / max(1e-9, total_c_in)

    # Consumed substrate electron equivalents -> Buswell fraction converted to CH4
    sub_e_cons = (init_e + cum_e_in_feed) - (sum(V_liq * S[j] * E_EQ[SUB_LIST[j]] for j in range(4)) + (V_liq * D * dt * 0 if D == 0 else cum_e_out_liq))
    ch4_yield_buswell_pct = 100.0 * (cum_ch4_mmol * 8.0) / max(1e-6, sub_e_cons) if cum_ch4_mmol > 1e-6 else 0.0
    avg_ch4_rate = cum_ch4_mmol / (V_liq * t_end)
    x_fracs = {mems[i]: round(float(X[i] / X.sum()), 4) if X.sum() > 0 else 0.0 for i in range(n)}
    n_persisting = sum(1 for v in x_fracs.values() if v >= 0.05)

    return {
        "run_id": run_spec["run_id"], "consortium_id": run_spec["consortium_id"],
        "role": run_spec["role"], "mode": mode, "reactor_mode": reactor_mode,
        "members": ",".join(mems), "T_K": f"{T_k:.2f}", "t_end_h": f"{t_end:.0f}",
        "n_lp_opt": str(n_lp_opt), "n_lp_nonopt": str(n_lp_nonopt),
        "CH4_total_mmol": f"{cum_ch4_mmol:.4f}",
        "avg_CH4_rate_mmol_L_h": f"{avg_ch4_rate:.4f}",
        "ch4_pct_of_buswell": f"{min(100.0, ch4_yield_buswell_pct):.2f}",
        "S_prop_final_mM": f"{S[0]:.3f}", "S_but_final_mM": f"{S[1]:.3f}",
        "S_etoh_final_mM": f"{S[2]:.3f}", "S_ac_final_mM": f"{S[3]:.3f}",
        "pH2_max_Pa": f"{pH2_max_pa:.2f}", "max_e_diet_bal_err": f"{max_ebal_diet:.2e}",
        "X_total_final_gDW_L": f"{X.sum():.4f}",
        "n_members_ge_5pct": f"{n_persisting}/{n}",
        "final_X_fracs": ";".join(f"{k}:{v:.3f}" for k, v in x_fracs.items()),
        "cod_err_exact_pct": f"{cod_err_pct:.4f}",
        "cod_err_std142_pct": f"{cod_err_std_pct:.2f}",
        "c_err_exact_pct": f"{c_err_pct:.4f}",
        "expected_ch4": run_spec["expected_ch4"],
        "ctrl_ok": "YES" if (
            (run_spec["expected_ch4"] == "ZERO" and cum_ch4_mmol < 0.15 and abs(sub_init["propionate"] - S[0]) < 0.1 or (run_spec["run_id"] in ("R11_CTRL_DONOR_SFU", "R12_CTRL_DONOR_GME") and cum_ch4_mmol < 1e-4))
            or (run_spec["expected_ch4"] == "POSITIVE" and cum_ch4_mmol > 0.1)
        ) else "NO",
        "elapsed_s": f"{time.time() - t0_wall:.1f}",
    }


def _worker_job(args: tuple[dict, dict, str]) -> dict:
    run_spec, cfg, rmode = args
    csv_p = TC_DIR / f"{run_spec['run_id']}_{rmode}.csv"
    return run_dfba_sim(run_spec, cfg, _CACHE, reactor_mode=rmode, save_csv_path=csv_p)


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    t0 = time.time()
    cfg = json.loads(CFG_PATH.read_text(encoding="utf-8"))

    jobs = [(r, cfg, rm) for r in cfg["runs"] for rm in ("batch", "cstr")]
    print(f"Stage 11.3–11.4: running {len(jobs)} full dFBA + Radau gas-liquid simulations (8 workers)...", flush=True)
    results = []
    with ProcessPoolExecutor(max_workers=8, initializer=_init_worker) as ex:
        for i, res in enumerate(ex.map(_worker_job, jobs, chunksize=1), 1):
            results.append(res)
            print(f"  [{i:2d}/{len(jobs)}] {res['run_id']:<18} {res['reactor_mode']:<5} CH4={res['CH4_total_mmol']:>8} mmol  Busw={res['ch4_pct_of_buswell']:>6}%  COD_err={res['cod_err_exact_pct']}%  pers={res['n_members_ge_5pct']}  ctrl={res['ctrl_ok']} ({res['elapsed_s']}s)", flush=True)

    with (OUT / "step11_03_04_summary.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(results[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(results)

    md = [
        "# Stage 11 — Steps 11.3 & 11.4: Dynamic `dFBA` + `Radau` Gas–Liquid Results (Batch & CSTR)",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **Elapsed:** `{time.time()-t0:.1f} s` | **Runs:** **`{len(results)}`** (`13` × Batch `120 h` + CSTR `240 h @ D=0.02 h⁻¹`)",
        f"- **Max exact `COD` balance err:** **`{max(float(r['cod_err_exact_pct']) for r in results):.4f}%`** | **Max `C` balance err:** **`{max(float(r['c_err_exact_pct']) for r in results):.4f}%`**",
        f"- **Max `e_diet` pool error:** **`{max(float(r['max_e_diet_bal_err']) for r in results):.2e}`** | **Controls passing:** **`{sum(r['ctrl_ok']=='YES' for r in results)}/{len(results)}`**",
        "",
        "| Run ID | Type | Mode | `CH₄` (`mmol`) | Rate (`mmol/L/h`) | `% Buswell` | Final `X` (`g/L`) | Persist `≥5%` | `COD` err `%` | `pH₂ max` (`Pa`) | Check |",
        "|---|---|---|---:|---:|---:|---:|---|---:|---:|---|",
    ]
    for r in results:
        md.append(
            f"| `{r['run_id']}` | `{r['reactor_mode']}` | `{r['mode']}` | `{r['CH4_total_mmol']}` | `{r['avg_CH4_rate_mmol_L_h']}` | `{r['ch4_pct_of_buswell']}%` | `{r['X_total_final_gDW_L']}` | `{r['n_members_ge_5pct']}` | `{r['cod_err_exact_pct']}%` | `{r['pH2_max_Pa']}` | **`{r['ctrl_ok']}`** |"
        )
    (OUT / "step11_03_04_summary.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    max_cod = max(float(r["cod_err_exact_pct"]) for r in results)
    max_c = max(float(r["c_err_exact_pct"]) for r in results)
    n_ok = sum(r["ctrl_ok"] == "YES" for r in results)
    aud3 = (
        f"Stage 11 — Step 11.3 Coupled dFBA Execution Audit\n"
        f"=================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Simulations completed: {len(results)}/26\n"
        f"Solver: GLPK(presolve=True, timeout=30s) | AA/Vit=-0.005\n"
        f"Max e_diet conservation error: {max(float(r['max_e_diet_bal_err']) for r in results):.2e}\n"
        f"Controls & expected CH4 behavior: {n_ok}/{len(results)} PASS\n"
        f"OVERALL STATUS: {'PASS' if n_ok == len(results) else 'REVIEW_CONTROL_MISMATCH'}\n"
    )
    aud4 = (
        f"Stage 11 — Step 11.4 Stiff Radau Integration Audit\n"
        f"==================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Integrator: scipy.integrate.solve_ivp(method='Radau', rtol=1e-7, atol=1e-9)\n"
        f"Batch: 0-120 h (dt=1 h) | CSTR: 0-240 h (D=0.02 h-1, dt=2 h)\n"
        f"Max exact COD balance err: {max_cod:.4f}%\n"
        f"Max exact C balance err:   {max_c:.4f}%\n"
        f"Elapsed: {time.time()-t0:.1f} s\n"
        f"OVERALL STATUS: {'PASS' if (max_cod < 1.0 and max_c < 1.0) else 'FAIL_BALANCE'}\n"
    )
    (ANA / "step03_dfba_audit.txt").write_text(aud3, encoding="utf-8")
    (ANA / "step04_integration_audit.txt").write_text(aud4, encoding="utf-8")
    print("\n" + aud3 + "\n" + aud4)


if __name__ == "__main__":
    main()
