#!/usr/bin/env python3
"""
Stage 9 Core Engine: Exact Multi-Species `SteadyCom` (2-5 Members, Chan et al. 2017)
Supports BOTH:
  - Fixed-parameter feasibility check at dilution rate `D` (1 LP!) — fast LHS/OAT sweeps!
  - Exact maximum sustainable common growth rate `mu*` (15-step binary search, ±7e-6 h-1!)
Features:
  - Strictly conserved `e_diet_pool` (`EX_POOL_e_diet = (0, 0)`) — asserts |sum v_e_diet| < 1e-4!
  - In DIET mode: H2 (`cpd11640`) & formate (`cpd00047`) member exchanges strictly closed `(0, 0)`!
  - In MIET mode: `e_diet` strictly closed `(0, 0)`!
  - Stage 7.6 & 8.6 hygiene enforced on every member:
      O2 = (0, 0), gsu fumarate = (0, 0), CO export (`cpd00204`) = 0, L-Cys >= -0.05,
      AA/Vit trace cap ±0.05, SO4 external >= -0.01, Fe3+ external >= -0.01,
      Archaea prop/but/etoh uptake strictly 0 (never steal VFA/EtOH from oxidisers!).
  - Exact thermodynamic gate `dG'_check(pool, modules, pH2_Pa, formate_uM)` from Step 8.6B!
  - Supports variable biomass fractions `X_i in [X_floor, 1]` with `sum X_i == 1`, AND optional
    fixed total oxidiser fraction `X_ox_total` for Step 9.4 abundance-ratio sweeps!
"""

from __future__ import annotations

import logging
import math
from pathlib import Path

import cobra
from cobra import Metabolite, Model, Reaction

logging.disable(logging.CRITICAL)

R_KJ = 8.314462618e-3

# Core substrate canonical ModelSEED IDs
SUB_CPDS = {
    "propionate": "cpd00141",
    "butyrate": "cpd00211",
    "ethanol": "cpd00363",
    "acetate": "cpd00029",
}
OXIDISERS_ALL = {"dpr", "gme", "gsu", "pth", "sat", "sfu", "swo"}
ARCHAEA_ALL = {"mac", "mba", "mbg", "mcj", "metz", "mfi", "mhu", "mma", "mth", "mthr", "mvc"}

SHARED_BASE = {
    "cpd00001", "cpd00067", "cpd00013", "cpd00009", "cpd00011", "cpd01024",
    "cpd00239", "cpd00029", "cpd00048", "cpd10515", "cpd10516",
    "cpd00063", "cpd00205", "cpd00254", "cpd00099", "cpd00030", "cpd00034", "cpd00149", "cpd00058",
    "cpd00141", "cpd00211", "cpd00363",  # Prop, But, EtOH shared so every oxidiser gets its substrate!
    # Trace AA & vitamins (capped ±0.05)
    "cpd00084", "cpd00054", "cpd00033", "cpd00060", "cpd00119", "cpd00039",
    "cpd00129", "cpd00161", "cpd00069", "cpd00220", "cpd00443", "cpd00104",
    "cpd00305", "cpd00166", "cpd00107", "cpd00156", "cpd00066",
}
SHARED_MIET_EXTRA = {"cpd11640", "cpd00047"}  # H2, formate
AA_VIT_CPDS = {
    "cpd00084", "cpd00054", "cpd00033", "cpd00060", "cpd00119", "cpd00039",
    "cpd00129", "cpd00161", "cpd00069", "cpd00220", "cpd00443", "cpd00104",
    "cpd00305", "cpd00166", "cpd00107", "cpd00156", "cpd00066",
}

POOL_FEED_DEFAULT = {
    "cpd00001": (-1000.0, 1000.0),
    "cpd00067": (-1000.0, 1000.0),
    "cpd00013": (-100.0, 1000.0),
    "cpd00009": (-100.0, 1000.0),
    "cpd00011": (-50.0, 1000.0),
    "cpd01024": (0.0, 1000.0),     # CH4 export only
    "cpd00239": (-5.0, 1000.0),    # H2S
    "cpd00048": (-0.01, 1000.0),   # SO4 trace only (no SRB cheating!)
    "cpd10515": (-10.0, 1000.0),   # Fe2+
    "cpd10516": (-0.01, 1000.0),   # Fe3+ trace only (no bulk Fe3+ sink!)
    "cpd00063": (-100.0, 1000.0), "cpd00205": (-100.0, 1000.0), "cpd00254": (-100.0, 1000.0),
    "cpd00099": (-100.0, 1000.0), "cpd00030": (-10.0, 1000.0), "cpd00034": (-10.0, 1000.0),
    "cpd00149": (-10.0, 1000.0), "cpd00058": (-10.0, 1000.0),
    # Trace AA/Vit (capped -0.05 so L-Cys/Ser/Val/Leu never act as bulk C!)
    "cpd00084": (-0.05, 1000.0), "cpd00054": (-0.05, 1000.0), "cpd00033": (-0.05, 1000.0),
    "cpd00060": (-0.05, 1000.0), "cpd00119": (-0.05, 1000.0), "cpd00039": (-0.05, 1000.0),
    "cpd00129": (-0.05, 1000.0), "cpd00161": (-0.05, 1000.0), "cpd00069": (-0.05, 1000.0),
    "cpd00220": (-0.02, 1000.0), "cpd00443": (-0.02, 1000.0), "cpd00104": (-0.02, 1000.0),
    "cpd00305": (-0.02, 1000.0), "cpd00166": (-0.02, 1000.0),
    "cpd00107": (-0.05, 1000.0), "cpd00156": (-0.05, 1000.0), "cpd00066": (-0.05, 1000.0),
    # Closed internal intermediates (produced/consumed strictly inside community!)
    "cpd11640": (0.0, 1000.0),
    "cpd00047": (0.0, 1000.0),
    "e_diet": (0.0, 0.0),          # STRICT electron conservation!
}

NOMINAL_SUB_FEED = {
    "propionate": -1.5,
    "butyrate": -1.0,
    "ethanol": -1.5,
    "acetate": -1.0,
}

def h2_aq(p_pa: float, T_k: float) -> float:
    return (p_pa / 101325.0) * 7.8e-4 * math.exp(500.0 * (1.0 / T_k - 1.0 / 298.15))


def _dgb_from_pcrit(n_h2: int, p_crit_pa: float, T_k: float) -> float:
    """Exact dG_base (kJ/mol) such that dG_base + n_h2*R*T*ln(h2_aq(p_crit_pa, T_k)) == 0.0."""
    return -n_h2 * R_KJ * T_k * math.log(h2_aq(p_crit_pa, T_k))


# Exact back-calculated from verified Step 7.3b / 8.4 / 8.6B p_crit values (zero hand-math errors!):
DG_BASE_35C = {
    "M1":   (3,  _dgb_from_pcrit(3,  8.25,     308.15)),  # Step 7.3b: -16.22 @ 1 Pa, +1.48 @ 10 Pa
    "M2":   (2,  _dgb_from_pcrit(2,  59.32,    308.15)),  # Step 7.3b: -20.92 @ 1 Pa, -9.12 @ 10 Pa
    "M3":   (2,  _dgb_from_pcrit(2,  19239.37, 308.15)),  # Step 7.3b: -50.55 @ 1 Pa, -38.75 @ 10 Pa
    "SAOB": (4,  _dgb_from_pcrit(4,  4.85,     308.15)),  # Step 7.3b: -16.17 @ 1 Pa, +7.43 @ 10 Pa
    "M4":   (-4, _dgb_from_pcrit(-4, 0.39,     308.15)),  # Step 7.3b:  -9.55 @ 1 Pa, -33.14 @ 10 Pa
}
DG_BASE_55C_VH = {
    "M1":   (3,  _dgb_from_pcrit(3,  26.82,    328.15)),  # Step 8.6B van 't Hoff p_crit
    "M2":   (2,  _dgb_from_pcrit(2,  185.74,   328.15)),
    "M3":   (2,  _dgb_from_pcrit(2,  47713.22, 328.15)),
    "SAOB": (4,  _dgb_from_pcrit(4,  14.41,    328.15)),
    "M4":   (-4, _dgb_from_pcrit(-4, 1.90,     328.15)),
}


def thermo_margin_kJ(pool: str, mode: str, modules_present: set[str], pH2_pa: float, for_uM: float = 1.0) -> tuple[bool, float]:
    """Return (all_feasible_dG_lt_0, min_margin_minus_dG_kJ_mol) using verified Step 8.4/8.6B constants.
    In DIET mode, net Prop/But/EtOH/Ac -> CH4 reactions are H2-independent and strongly exergonic (-24 to -116 kJ/mol).
    """
    if mode == "DIET":
        net_dgs = {"M1": -93.50, "M2": -51.39, "M3": -110.64, "M5": -25.72} if pool == "Pool_A" else {"M1": -96.76, "M2": -58.71, "M3": -116.19, "M5": -23.96}
        vals = [net_dgs[m] for m in modules_present if m in net_dgs]
        if not vals:
            vals = [-25.72 if pool == "Pool_A" else -23.96]
        worst = max(vals)  # least negative
        return (worst < 0.0), -worst

    # MIET mode: check donor H2 oxidation + M4 (and SAOB if gsu/acetate oxidation without M5) + M1->For if formate > 3.99 uM
    T_k = 308.15 if pool == "Pool_A" else 328.15
    tbl = DG_BASE_35C if pool == "Pool_A" else DG_BASE_55C_VH
    h2m = h2_aq(max(pH2_pa, 1e-4), T_k)
    dgs = []
    # Always require M4 when hydrogenotrophs are present (or active MIET transfer)
    for mod in ("M1", "M2", "M3", "M4"):
        if mod in modules_present or mod == "M4":
            n_h2, dgb = tbl[mod]
            dgs.append(dgb + n_h2 * R_KJ * T_k * math.log(h2m))
    # Also check SAOB only when explicitly flagged (e.g., gsu)
    if "SAOB" in modules_present:
        n_h2, dgb = tbl["SAOB"]
        dgs.append(dgb + n_h2 * R_KJ * T_k * math.log(h2m))
    # Check formate ceiling at 35 C (from Step 8.6B: crit = 3.99 uM)
    if pool == "Pool_A" and "M1" in modules_present and for_uM > 3.99:
        # Approximate penalty relative to 3.99 uM: +3*R*T*ln([For]/3.99)
        dgs.append(3.0 * R_KJ * T_k * math.log(for_uM / 3.99))
    worst = max(dgs)
    return (worst < 0.0), -worst


def load_member_cache(harm_dir: Path, codes: list[str] | None = None) -> dict[str, dict]:
    """Preload harmonized SBMLs into compact pure-Python dicts (fast serialization & zero XML re-reads!)."""
    cache = {}
    paths = sorted(harm_dir.glob("*.xml")) if codes is None else [harm_dir / f"{c}.xml" for c in codes]
    for xp in paths:
        code = xp.stem
        m = cobra.io.read_sbml_model(str(xp))
        bio_r = [r.id for r in m.reactions if r.objective_coefficient != 0]
        assert len(bio_r) == 1, f"{code} expected 1 biomass objective, got {bio_r}"
        mets = [(mt.id, mt.compartment) for mt in m.metabolites]
        rxns = []
        for rx in m.reactions:
            sto = [(mt.id, float(v)) for mt, v in rx.metabolites.items()]
            rxns.append((rx.id, float(rx.lower_bound), float(rx.upper_bound), sto))
        cache[code] = {
            "code": code,
            "bio": bio_r[0],
            "has_e_diet": "EX_e_diet_e0" in m.reactions,
            "is_ox": code in OXIDISERS_ALL,
            "is_archaea": code in ARCHAEA_ALL,
            "mets": mets,
            "rxns": rxns,
        }
    return cache


def build_steadycom_model(
    member_data: list[dict],
    mode: str,
    sub_feed: dict[str, float] | None = None,
    diet_cap: float = 80.0,
    x_floor: float = 0.05,
    x_ox_frac: float | None = None,
    presolve: bool = True,
    timeout_s: int = 30,
):
    """Build exact multi-species SteadyCom LP template (2-5 members) with conserved e_diet_pool."""
    sub_feed = sub_feed or NOMINAL_SUB_FEED
    comm = Model(f"SC_{'_'.join(d['code'] for d in member_data)}_{mode}")
    shared_set = set(SHARED_BASE)
    if mode == "MIET":
        shared_set |= SHARED_MIET_EXTRA
    else:
        shared_set.add("e_diet")

    n = len(member_data)
    assert x_floor * n <= 1.0 + 1e-9, f"x_floor={x_floor} impossible for n={n}"

    x_vars = {}
    ox_vars, me_vars = [], []
    for i, d in enumerate(member_data):
        tag = f"m{i}"
        xv = comm.problem.Variable(f"X_{d['code']}", lb=x_floor, ub=1.0 - x_floor * (n - 1))
        x_vars[tag] = xv
        if d["is_ox"]:
            ox_vars.append(xv)
        else:
            me_vars.append(xv)
    comm.add_cons_vars(list(x_vars.values()))
    comm.add_cons_vars([comm.problem.Constraint(sum(x_vars.values()), lb=1.0, ub=1.0, name="sum_X_1")])

    # Optional fixed total oxidiser fraction constraint (for Step 9.4 abundance-ratio sweep!)
    if x_ox_frac is not None and ox_vars and me_vars:
        # Clamp feasibly within [len(ox)*x_floor, 1 - len(me)*x_floor]
        lo_ox = len(ox_vars) * x_floor
        hi_ox = 1.0 - len(me_vars) * x_floor
        tgt = max(lo_ox, min(hi_ox, x_ox_frac))
        comm.add_cons_vars([comm.problem.Constraint(sum(ox_vars), lb=tgt, ub=tgt, name="fixed_X_ox")])

    pool_mets: dict[str, Metabolite] = {}
    pool_feed_map = dict(POOL_FEED_DEFAULT)
    for k, v in sub_feed.items():
        pool_feed_map[SUB_CPDS[k]] = (float(v), 1000.0)

    def get_pool_met(cpd: str) -> Metabolite:
        if cpd not in pool_mets:
            pm = Metabolite(f"{cpd}_pool", compartment="pool")
            pool_mets[cpd] = pm
            comm.add_metabolites([pm])
            rx = Reaction(f"EX_POOL_{cpd}")
            rx.add_metabolites({pm: -1.0})
            rx.bounds = pool_feed_map.get(cpd, (0.0, 1000.0))
            comm.add_reactions([rx])
        return pool_mets[cpd]

    bio_rxns = {}
    scaled_cons = []
    e_diet_rxn_ids = {}

    for i, d in enumerate(member_data):
        tag = f"m{i}"
        code = d["code"]
        xv = x_vars[tag]
        met_map = {}
        new_mets = []
        for mid, comp in d["mets"]:
            nm = Metabolite(f"{tag}__{mid}", compartment=f"{tag}_{comp}")
            met_map[mid] = nm
            new_mets.append(nm)
        comm.add_metabolites(new_mets)

        new_rxns = []
        orig_bounds = []
        for rid, lb, ub, sto in d["rxns"]:
            is_ex = rid.startswith("EX_")
            stoich = {met_map[mid]: v for mid, v in sto}
            if is_ex and len(sto) == 1:
                ext_id = sto[0][0]
                cpd = ext_id[:-3] if ext_id.endswith("_e0") else ext_id
                if cpd == "cpd00007":
                    lb, ub = 0.0, 0.0
                elif code == "gsu" and cpd == "cpd00106":
                    lb, ub = 0.0, 0.0
                elif cpd == "cpd00204":  # block CO export shuttle
                    lb, ub = max(lb, 0.0), 0.0
                elif d["is_archaea"] and cpd in ("cpd00141", "cpd00211", "cpd00363"):
                    lb, ub = 0.0, max(ub, 0.0)  # Archaea never consume VFA/EtOH!
                elif mode == "DIET" and cpd in ("cpd11640", "cpd00047"):
                    lb, ub = 0.0, 0.0
                elif mode == "MIET" and cpd == "e_diet":
                    lb, ub = 0.0, 0.0
                elif cpd in shared_set:
                    coeff = sto[0][1]
                    stoich[get_pool_met(cpd)] = -coeff
                    if cpd == "e_diet":
                        if d["is_ox"]:
                            lb, ub = 0.0, float(diet_cap)
                        else:
                            lb, ub = -float(diet_cap), 0.0
                        e_diet_rxn_ids[code] = f"{tag}__{rid}"
                    elif cpd in ("cpd00029", "cpd11640", "cpd00047", "cpd01024", "cpd00011"):
                        lb, ub = -100.0, 100.0
                    elif cpd in ("cpd00141", "cpd00211", "cpd00363"):
                        lb, ub = -100.0, 100.0  # pool exchange caps actual total reactor feed!
                    elif cpd in AA_VIT_CPDS:
                        lb, ub = -0.05, 0.05
                    elif cpd in ("cpd00048", "cpd10516"):
                        lb, ub = -0.1, 100.0
                    else:
                        lb, ub = min(lb, -100.0), max(ub, 100.0)
                else:
                    lb = max(lb, -0.05) if lb < 0 else lb

            nr = Reaction(f"{tag}__{rid}", lower_bound=min(lb, 0.0) if lb < 0 else 0.0, upper_bound=max(ub, 0.0) if ub > 0 else 0.0)
            nr.add_metabolites(stoich)
            new_rxns.append(nr)
            orig_bounds.append((nr.id, lb, ub))
        comm.add_reactions(new_rxns)

        for nrid, lb, ub in orig_bounds:
            rx = comm.reactions.get_by_id(nrid)
            if lb != 0.0 and lb > -1000.0:
                scaled_cons.append(comm.problem.Constraint(rx.flux_expression - lb * xv, lb=0.0, name=f"lb_{nrid}"))
            if ub != 0.0 and ub < 1000.0:
                scaled_cons.append(comm.problem.Constraint(rx.flux_expression - ub * xv, ub=0.0, name=f"ub_{nrid}"))
        bio_rxns[tag] = comm.reactions.get_by_id(f"{tag}__{d['bio']}")

    comm.add_cons_vars(scaled_cons)
    comm.solver = "glpk"
    comm.solver.configuration.timeout = timeout_s
    comm.solver.configuration.presolve = presolve

    mu_cons = {}
    for tag, rbio in bio_rxns.items():
        con = comm.problem.Constraint(rbio.flux_expression, lb=0.0, ub=0.0, name=f"sc_mu_{tag}")
        mu_cons[tag] = con
    comm.add_cons_vars(list(mu_cons.values()))

    obj_rx = comm.reactions.get_by_id("EX_POOL_cpd01024") if "EX_POOL_cpd01024" in comm.reactions else next(iter(bio_rxns.values()))
    comm.objective = obj_rx
    comm.objective_direction = "max"
    return comm, mu_cons, x_vars, e_diet_rxn_ids


def classify_lp_solution(
    sol,
    comm,
    member_data: list[dict],
    x_floor: float,
    mode: str = "MIET",
    e_diet_ids: dict[str, str] | None = None,
    bound_tol: float = 1e-4,
    sum_tol: float = 1e-3,
    ebal_tol: float = 1e-4,
) -> tuple[str, dict[str, float], float]:
    """Classify an optlang/GLPK solve WITHOUT conflating timeouts or bound violations with infeasibility.

    Returns (classification, X_dict, e_bal_err) where classification is one of:
      OPTIMAL | PROVEN_INFEASIBLE | TIME_LIMIT | UNBOUNDED | BOUND_VIOLATION | NUMERIC_ERROR | UNKNOWN_<status>
    """
    raw = str(getattr(sol, "status", "unknown")).lower() if sol is not None else "none"
    if raw == "time_limit":
        return "TIME_LIMIT", {}, 0.0
    if raw == "infeasible":
        return "PROVEN_INFEASIBLE", {}, 0.0
    if raw == "unbounded":
        return "UNBOUNDED", {}, 0.0
    if raw in ("undefined", "numeric", "numerical_error", "infeasible_or_unbounded"):
        return "NUMERIC_ERROR", {}, 0.0
    if raw != "optimal":
        return f"UNKNOWN_{raw.upper()}", {}, 0.0

    x_out: dict[str, float] = {}
    for d in member_data:
        val = comm.solver.variables[f"X_{d['code']}"].primal
        if val is None or not math.isfinite(float(val)):
            return "NUMERIC_ERROR", {}, 0.0
        x_out[d["code"]] = float(val)
    sum_x = sum(x_out.values())
    if any(v < x_floor - bound_tol or v > 1.0 + bound_tol for v in x_out.values()) or abs(sum_x - 1.0) > sum_tol:
        return "BOUND_VIOLATION", x_out, 0.0

    e_err = 0.0
    if mode == "DIET" and e_diet_ids:
        fl = sol.fluxes
        v_ed_ox = sum(float(fl.get(rid, 0.0)) for c, rid in e_diet_ids.items() if c in OXIDISERS_ALL)
        v_ed_me = sum(float(fl.get(rid, 0.0)) for c, rid in e_diet_ids.items() if c in ARCHAEA_ALL)
        e_err = abs(v_ed_ox + v_ed_me)
        if e_err > ebal_tol:
            return "NUMERIC_ERROR", x_out, e_err
    return "OPTIMAL", x_out, e_err


def solve_steadycom_max_mu(
    member_data: list[dict],
    mode: str,
    sub_feed: dict[str, float] | None = None,
    diet_cap: float = 80.0,
    x_floor: float = 0.05,
    x_ox_frac: float | None = None,
    n_iter: int = 14,
    presolve: bool = True,
    timeout_s: int = 30,
) -> dict:
    """Solve exact SteadyCom maximum common growth rate `mu*` via binary search with strict status & bound validation."""
    comm, mu_cons, x_vars, e_diet_ids = build_steadycom_model(
        member_data, mode, sub_feed=sub_feed, diet_cap=diet_cap, x_floor=x_floor,
        x_ox_frac=x_ox_frac, presolve=presolve, timeout_s=timeout_s,
    )

    def try_mu(mu: float):
        for tag, con in mu_cons.items():
            con.set_linear_coefficients({x_vars[tag]: -mu})
        sol = comm.optimize()
        cls, x_d, e_err = classify_lp_solution(sol, comm, member_data, x_floor, mode=mode, e_diet_ids=e_diet_ids)
        return sol, cls, x_d, e_err

    s0, cls0, x0, e0 = try_mu(0.0005)
    if cls0 != "OPTIMAL":
        high_status = "INFEASIBLE" if cls0 == "PROVEN_INFEASIBLE" else cls0
        return {
            "status": high_status, "raw_status": cls0,
            "mu_star": 0.0, "v_CH4": 0.0, "v_e_diet_ox": 0.0, "e_bal_err": e0,
            "X": x0, "v_H2_net_ox": 0.0, "v_For_net_ox": 0.0, "v_Ac_net_ox": 0.0,
        }

    lo, hi, best_sol, best_x, best_e = 0.0005, 0.20, s0, x0, e0
    saw_non_proven = False
    s_hi, cls_hi, x_hi, e_hi = try_mu(hi)
    if cls_hi == "OPTIMAL":
        lo, hi, best_sol, best_x, best_e = 0.20, 0.45, s_hi, x_hi, e_hi
    elif cls_hi != "PROVEN_INFEASIBLE":
        saw_non_proven = True

    for _ in range(n_iter):
        mid = 0.5 * (lo + hi)
        s, cls, x_d, e_err = try_mu(mid)
        if cls == "OPTIMAL":
            lo, best_sol, best_x, best_e = mid, s, x_d, e_err
        else:
            if cls != "PROVEN_INFEASIBLE":
                saw_non_proven = True
            hi = mid

    fl = best_sol.fluxes
    x_out = {k: round(v, 4) for k, v in best_x.items()}
    v_ch4 = float(fl.get("EX_POOL_cpd01024", 0.0))
    v_ed_ox = sum(float(fl.get(rid, 0.0)) for c, rid in e_diet_ids.items() if c in OXIDISERS_ALL)
    v_h2_ox = sum(max(0.0, float(fl.get(f"m{i}__EX_cpd11640_e0", 0.0))) for i, d in enumerate(member_data) if d["is_ox"])
    v_for_ox = sum(max(0.0, float(fl.get(f"m{i}__EX_cpd00047_e0", 0.0))) for i, d in enumerate(member_data) if d["is_ox"])
    v_ac_ox = sum(max(0.0, float(fl.get(f"m{i}__EX_cpd00029_e0", 0.0))) for i, d in enumerate(member_data) if d["is_ox"])
    return {
        "status": "FEASIBLE",
        "raw_status": "OPTIMAL_BISECT_UNCERTAIN_UPPER" if saw_non_proven else "OPTIMAL",
        "mu_star": lo,
        "v_CH4": v_ch4,
        "v_e_diet_ox": v_ed_ox,
        "e_bal_err": best_e,
        "X": x_out,
        "v_H2_net_ox": v_h2_ox,
        "v_For_net_ox": v_for_ox,
        "v_Ac_net_ox": v_ac_ox,
    }


def check_steadycom_at_D(
    comm, mu_cons, x_vars, target_D: float
) -> tuple[bool, float]:
    """Single-LP feasibility check: can the community sustain dilution rate `target_D` with all X_i >= x_floor?"""
    for tag, con in mu_cons.items():
        con.set_linear_coefficients({x_vars[tag]: -target_D})
    sol = comm.optimize()
    if sol.status == "optimal":
        return True, float(sol.objective_value or 0.0)
    return False, 0.0
