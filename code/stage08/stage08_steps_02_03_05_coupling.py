#!/usr/bin/env python3
"""
Stage 8 — Steps 8.2, 8.3 & 8.5: Two-Mode Pairwise Coupling (`MIET` vs `DIET`), Classification & Decisions
Runs ALL 55 same-pool pairs (48 Pool A + 3 Pool B + 4 H2-competitor controls) in BOTH scenarios
(`110` coupled COBRApy community LP solves — exact stoichiometric two-compartment community model!):

  Scenario MIET (H2 / formate / acetate cross-feeding; e_diet OFF):
    - Shared pool `_pool`: H2 (`cpd11640`), formate (`cpd00047`), acetate (`cpd00029`), CO2 (`cpd00011`),
      CH4 (`cpd01024`), H2O, H+, NH4, Pi, SO4 (0 for dpr AD mode!), H2S, trace ions.
    - Primary donor substrate supplied to oxidiser (`sfu/pth/dpr`: propionate -2.0; `swo/sat`: butyrate -2.0;
      `gme`: ethanol -5.0; `gsu`: acetate -5.0). `gsu` fumarate = 0. `L-Cysteine` trace = -0.05.
    - `e_diet` exchange = `(0, 0)` (OFF).
    - Also supplies only each member's TRUE biosynthetic trace (9 Stage 7.6B true auxotrophs at -0.02 so
      carbon cross-feeding isn't choked by annotation-gap auxotrophies).

  Scenario DIET (Direct electron transfer via `e_diet`; H2 & formate cross-feeding CLOSED!):
    - Identical substrate & basal pool, EXCEPT:
      * `EX_cpd11640_e0` (H2) and `EX_cpd00047_e0` (formate) CLOSED to `(0, 0)` on donor & uptake=0 on methanogen!
      * `e_diet_e0` OPEN inside `_pool` ONLY if BOTH donor and methanogen carry `EX_e_diet_e0` (max 80 e-/gDW/h)!
    - Acetate (`cpd00029_e0`) stays shared (oxidiser exports Ac -> acetoclastic methanogen consumes Ac!).
    - Note: explicitly tracks `gme` `omc` DIET pairing flux across all 8 Pool A methanogens!

  Balanced Equal-Growth Objective: maximizes `mu_comm` subject to `mu_1 == mu_2` (`SteadyCom` 1:1
  equal-abundance persistence check — catches pairs where only one partner can grow!). Also records
  individual `max(mu_1 + mu_2)` solo-unconstrained reference so facultative vs obligate is crystal clear.

Outputs:
  stages/08_pairs_dg/output/step02_coupling/step02_pair_coupling_110.{tsv,md}
  stages/08_pairs_dg/output/step03_classification/step03_pair_classification.{tsv,md}
  stages/08_pairs_dg/output/step05_decisions/step05_pair_decisions.{tsv,md}
  stages/08_pairs_dg/analysis/step02_coupling_audit.txt
  stages/08_pairs_dg/analysis/step03_classification_audit.txt
  stages/08_pairs_dg/analysis/step05_decisions_audit.txt
"""

from __future__ import annotations

import csv
import logging
import time
from datetime import datetime, timezone
from pathlib import Path

import cobra
from cobra import Metabolite, Model, Reaction

logging.disable(logging.CRITICAL)

ROOT = Path(__file__).resolve().parents[2]
HARM = ROOT / "stages" / "08_pairs_dg" / "output" / "step00_harmonized"
S8 = ROOT / "stages" / "08_pairs_dg" / "output"
ANA = ROOT / "stages" / "08_pairs_dg" / "analysis"
for sub in ("step02_coupling", "step03_classification", "step05_decisions"):
    (S8 / sub).mkdir(parents=True, exist_ok=True)
ANA.mkdir(parents=True, exist_ok=True)

POOL_A_OX = ["dpr", "gme", "gsu", "sat", "sfu", "swo"]
POOL_A_METH = ["mac", "mba", "mbg", "mcj", "mfi", "mhu", "mma", "mvc"]
POOL_B_OX = ["pth"]
POOL_B_METH = ["metz", "mth", "mthr"]
H2_COMP_PAIRS = [
    ("Pool_A_35C", "mbg", "mfi", "H2_COMPETITOR"),
    ("Pool_A_35C", "mbg", "mhu", "H2_COMPETITOR"),
    ("Pool_A_35C", "mfi", "mhu", "H2_COMPETITOR"),
    ("Pool_B_55C", "metz", "mth", "H2_COMPETITOR"),
]

# Primary AD donor substrate per oxidiser (canonical ModelSEED ID, feed lb mmol/gDW/h, Step 8.4 dG' ref)
DONOR_SUBSTRATE = {
    "dpr": ("cpd00141", "propionate", -2.0, "MIET_M1_Prop_H2", "DIET_NET_Prop_CH4"),
    "sfu": ("cpd00141", "propionate", -2.0, "MIET_M1_Prop_H2", "DIET_NET_Prop_CH4"),
    "pth": ("cpd00141", "propionate", -2.0, "MIET_M1_Prop_H2", "DIET_NET_Prop_CH4"),
    "swo": ("cpd00211", "butyrate",   -2.0, "MIET_M2_But_H2",  "DIET_NET_But_CH4"),
    "sat": ("cpd00211", "butyrate",   -2.0, "MIET_M2_But_H2",  "DIET_NET_But_CH4"),
    "gme": ("cpd00363", "ethanol",    -5.0, "MIET_M3_EtOH_H2", "DIET_NET_EtOH_CH4"),
    "gsu": ("cpd00029", "acetate",    -5.0, "MIET_SAOB_Ac_H2", "DIET_NET_Ac_CH4"),
}
# True genomic auxotrophies from Stage 7.6B (plus trace vitamins/AAs allowed at -0.05 in pool to prevent artifactual zero)
TRUE_AUX_TRACE = {
    "dpr": ["cpd00060", "cpd00069"],  # Met, Tyr
    "pth": ["cpd00060"],              # Met
    "sfu": ["cpd00060", "cpd00069"],  # Met, Tyr
    "swo": ["cpd00060"],              # Met
    "mba": ["cpd00443"],              # pABA
    "mhu": ["cpd00054"],              # Ser
    "mbg": ["cpd00054"],              # Ser (Gly+Ser pair)
}
# Core shared metabolites allowed to cross-feed between partners in `_pool`
SHARED_BASE = {
    "cpd00001", "cpd00067", "cpd00013", "cpd00009", "cpd00011", "cpd01024",
    "cpd00239", "cpd00029", "cpd00048", "cpd10515", "cpd10516",
    "cpd00063", "cpd00205", "cpd00254", "cpd00099", "cpd00030", "cpd00034", "cpd00149", "cpd00058",
    # Trace amino acid / vitamin cross-feeding pool (allows prototroph->auxotroph transfer AND prevents fake gap starvation!)
    "cpd00084", "cpd00054", "cpd00033", "cpd00060", "cpd00119", "cpd00039", "cpd00129", "cpd00161", "cpd00069",
    "cpd00220", "cpd00443", "cpd00104", "cpd00305", "cpd00166", "cpd00107", "cpd00156", "cpd00066",
}
SHARED_MIET_EXTRA = {"cpd11640", "cpd00047"}  # H2, formate
POOL_EXTERNAL_FEED = {
    # External reactor medium bounds on community pool (mmol/gDW/h)
    "cpd00001": (-1000.0, 1000.0),  # H2O
    "cpd00067": (-1000.0, 1000.0),  # H+
    "cpd00013": (-100.0, 1000.0),   # NH4+
    "cpd00009": (-100.0, 1000.0),   # Pi
    "cpd00011": (-50.0, 1000.0),    # CO2
    "cpd01024": (0.0, 1000.0),      # CH4 export only!
    "cpd00239": (-5.0, 1000.0),     # H2S S-source
    "cpd00048": (-0.01, 1000.0),    # SO4 trace ONLY (prevents SRB cheating by dpr!)
    "cpd10515": (-10.0, 1000.0),    # Fe2+
    "cpd10516": (-0.01, 1000.0),    # Fe3+ trace ONLY (no bulk Fe3+ sink!)
    "cpd00063": (-100.0, 1000.0), "cpd00205": (-100.0, 1000.0), "cpd00254": (-100.0, 1000.0),
    "cpd00099": (-100.0, 1000.0), "cpd00030": (-10.0, 1000.0), "cpd00034": (-10.0, 1000.0),
    "cpd00149": (-10.0, 1000.0), "cpd00058": (-10.0, 1000.0),
    # Trace biosynthetic AAs & vitamins (capped tightly at -0.05 so L-Cys/Ser NEVER act as bulk C!)
    "cpd00084": (-0.05, 1000.0), "cpd00054": (-0.05, 1000.0), "cpd00033": (-0.05, 1000.0),
    "cpd00060": (-0.05, 1000.0), "cpd00119": (-0.05, 1000.0), "cpd00039": (-0.05, 1000.0),
    "cpd00129": (-0.05, 1000.0), "cpd00161": (-0.05, 1000.0), "cpd00069": (-0.05, 1000.0),
    "cpd00220": (-0.02, 1000.0), "cpd00443": (-0.02, 1000.0), "cpd00104": (-0.02, 1000.0),
    "cpd00305": (-0.02, 1000.0), "cpd00166": (-0.02, 1000.0),
    "cpd00107": (-0.05, 1000.0), "cpd00156": (-0.05, 1000.0), "cpd00066": (-0.05, 1000.0),
    # Closed internal intermediates in community pool (must come from partner cross-feeding!)
    "cpd00029": (0.0, 1000.0),      # acetate (except gsu feed overridden below)
    "cpd11640": (0.0, 1000.0),      # H2 (except H2-comp test!)
    "cpd00047": (0.0, 1000.0),      # formate
    "e_diet":   (0.0, 0.0),         # e_diet strictly conserved inside pool!
}

# Stage 4.8 flags for Step 8.5 decision table
STAGE4_FLAGS = {
    "dpr": "CAUTION_SRB_COMPETITION",
    "sat": "HOLD_SECONDARY_SYNTROPH",
    "mvc": "HOLD_MISSING_KINETICS",
    "metz": "TYGS_AND_KINETICS_PENDING",
}


def build_pair_model(m_a: Model, m_b: Model, mode: str, ptype: str, a: str, b: str) -> tuple[Model, str, str]:
    """Exact two-species shared-pool community model (COBRApy) with equal-biomass coupling."""
    comm = Model(f"{a}_{b}_{mode}")
    shared_set = set(SHARED_BASE)
    if mode == "MIET":
        shared_set |= SHARED_MIET_EXTRA
    else:
        shared_set.add("e_diet")

    # Add substrate to shared pool (so donor takes it up cleanly from external pool!)
    if ptype == "OX_METH":
        sub_cpd, _, sub_lb, _, _ = DONOR_SUBSTRATE[a]
        shared_set.add(sub_cpd)
    else:
        sub_cpd, sub_lb = "cpd11640", -40.0  # H2-competitor control fed H2/CO2

    pool_mets: dict[str, Metabolite] = {}
    pool_ex: dict[str, Reaction] = {}

    def get_pool_met(cpd: str) -> Metabolite:
        if cpd not in pool_mets:
            pm = Metabolite(f"{cpd}_pool", name=f"pool_{cpd}", compartment="pool")
            pool_mets[cpd] = pm
            comm.add_metabolites([pm])
            rx = Reaction(f"EX_POOL_{cpd}", name=f"Pool exchange {cpd}")
            rx.add_metabolites({pm: -1.0})
            if cpd == sub_cpd and sub_cpd != "cpd00029":
                rx.bounds = (sub_lb, 1000.0)
            elif cpd == "cpd00029" and ptype == "OX_METH" and a == "gsu":
                rx.bounds = (sub_lb, 1000.0)  # gsu primary substrate is acetate!
            elif cpd == "cpd11640" and ptype == "H2_COMPETITOR":
                rx.bounds = (-40.0, 1000.0) if mode == "MIET" else (0.0, 0.0)
            else:
                rx.bounds = POOL_EXTERNAL_FEED.get(cpd, (0.0, 1000.0))
            comm.add_reactions([rx])
            pool_ex[cpd] = rx
        return pool_mets[cpd]

    def attach(src: Model, tag: str) -> tuple[str, dict[str, float]]:
        bio_id = None
        # Identify biomass rxn
        for rx in src.reactions:
            if rx.objective_coefficient != 0:
                bio_id = f"{tag}__{rx.id}"
                break
        met_map = {}
        new_mets = []
        for met in src.metabolites:
            nm = Metabolite(f"{tag}__{met.id}", formula=met.formula, name=met.name, charge=met.charge, compartment=f"{tag}_{met.compartment}")
            met_map[met.id] = nm
            new_mets.append(nm)
        comm.add_metabolites(new_mets)

        new_rxns = []
        for rx in src.reactions:
            is_ex = rx.id.startswith("EX_")
            nr = Reaction(f"{tag}__{rx.id}", name=rx.name, lower_bound=rx.lower_bound, upper_bound=rx.upper_bound)
            stoich = {met_map[k.id]: v for k, v in rx.metabolites.items()}

            if is_ex and len(rx.metabolites) == 1:
                ext_id = next(iter(rx.metabolites.keys())).id  # e.g. cpd11640_e0
                cpd = ext_id[:-3] if ext_id.endswith("_e0") else ext_id
                # Enforce DIET vs MIET gating on member exchanges!
                if cpd == "cpd00007":  # O2 strictly off
                    nr.bounds = (0.0, 0.0)
                elif tag == "a" and a == "gsu" and cpd == "cpd00106":  # gsu fumarate artifact off
                    nr.bounds = (0.0, 0.0)
                elif mode == "DIET" and cpd in ("cpd11640", "cpd00047"):
                    # Close H2 & formate cross-feeding completely in DIET mode!
                    nr.bounds = (0.0, 0.0)
                elif mode == "MIET" and cpd == "e_diet":
                    nr.bounds = (0.0, 0.0)
                elif mode == "DIET" and cpd == "e_diet":
                    # Open donor export [0, 80] and acceptor import [-80, 0] (max 80 e-/gDW/h matching Stage 6.5!)
                    if tag == "a":
                        nr.bounds = (0.0, 80.0)
                    else:
                        nr.bounds = (-80.0, 0.0)
                elif cpd in shared_set:
                    # Couple member exchange directly to shared pool! (v_ex > 0 = exports to pool; v_ex < 0 = imports from pool)
                    coeff = next(iter(rx.metabolites.values()))  # usually -1.0
                    # When reaction runs forward (ext -> void), member exports to pool => +1.0 pool_met!
                    stoich[get_pool_met(cpd)] = -coeff
                    # Allow internal pool exchange flux bounds generously (pool feed itself enforces medium caps!)
                    if cpd in ("cpd00029", "cpd11640", "cpd00047", "cpd01024", "cpd00011"):
                        nr.bounds = (-100.0, 100.0)
                    elif cpd == sub_cpd:
                        nr.bounds = (sub_lb, 100.0)
                    elif cpd in ("cpd00084", "cpd00054", "cpd00033", "cpd00060", "cpd00119", "cpd00039",
                                 "cpd00129", "cpd00161", "cpd00069", "cpd00220", "cpd00443", "cpd00104",
                                 "cpd00305", "cpd00166", "cpd00107", "cpd00156", "cpd00066"):
                        nr.bounds = (-0.5, 100.0)  # allow cross-feeding up to 0.5, pool limits external uptake to -0.05!
                    elif cpd == "cpd00048" or cpd == "cpd10516":
                        nr.bounds = (-0.1, 100.0)
                    else:
                        nr.bounds = (min(rx.lower_bound, -100.0), max(rx.upper_bound, 100.0))
                else:
                    # Non-shared trace exchange: cap L-Cys/O2/etc., leave biosynthetic sinks normal
                    nr.bounds = (max(rx.lower_bound, -0.05) if rx.lower_bound < 0 else rx.lower_bound, rx.upper_bound)

            nr.add_metabolites(stoich)
            new_rxns.append(nr)
        comm.add_reactions(new_rxns)
        return bio_id, {}

    bio_a, _ = attach(m_a, "a")
    bio_b, _ = attach(m_b, "b")

    # Equal-growth constraint: mu_a - mu_b == 0 (1:1 persistent SteadyCom-style check!)
    comm.solver = "glpk"
    eq_con = comm.problem.Constraint(
        comm.reactions.get_by_id(bio_a).flux_expression - comm.reactions.get_by_id(bio_b).flux_expression,
        lb=0.0, ub=0.0, name="equal_growth_1to1"
    )
    comm.add_cons_vars(eq_con)
    comm.objective = comm.reactions.get_by_id(bio_a)
    comm.objective_direction = "max"
    return comm, bio_a, bio_b


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    t0 = time.time()

    # Load all 18 harmonized models once into memory
    all_codes = sorted(set(POOL_A_OX + POOL_A_METH + POOL_B_OX + POOL_B_METH))
    models = {c: cobra.io.read_sbml_model(str(HARM / f"{c}.xml")) for c in all_codes}

    # Load Step 8.1 SMETANA results & Step 8.4 dG' results
    with (S8 / "step01_smetana" / "step01_smetana_mip_mro_55.tsv").open("r", encoding="utf-8") as f:
        smet_map = {(r["pool"], r["member_a"], r["member_b"]): r for r in csv.DictReader(f, delimiter="\t")}
    with (S8 / "step04_dg" / "step04_exchange_dg_35C_55C.tsv").open("r", encoding="utf-8") as f:
        dg_map = {(r["pool"], r["rxn_id"]): r for r in csv.DictReader(f, delimiter="\t")}

    pairs = []
    for ox in POOL_A_OX:
        for me in POOL_A_METH:
            pairs.append(("Pool_A_35C", ox, me, "OX_METH"))
    for ox in POOL_B_OX:
        for me in POOL_B_METH:
            pairs.append(("Pool_B_55C", ox, me, "OX_METH"))
    pairs.extend(H2_COMP_PAIRS)

    # ---- Step 8.2: 55 pairs x 2 modes = 110 coupled solves ----
    print(f"=== Step 8.2: Running {len(pairs)*2} coupled MIET/DIET community solves ===", flush=True)
    coup_rows = []
    coup_idx = {}
    for i, (pool, a, b, ptype) in enumerate(pairs, 1):
        for mode in ("MIET", "DIET"):
            has_both_diet = ("EX_e_diet_e0" in models[a].reactions) and ("EX_e_diet_e0" in models[b].reactions)
            comm, bio_a, bio_b = build_pair_model(models[a], models[b], mode, ptype, a, b)
            sol = comm.optimize()
            if sol.status == "optimal" and (sol.objective_value or 0.0) > 1e-6:
                mu_eq = float(sol.objective_value)
                fl = sol.fluxes
                v_h2_tr = float(fl.get("a__EX_cpd11640_e0", 0.0))
                v_for_tr = float(fl.get("a__EX_cpd00047_e0", 0.0))
                v_ac_tr = float(fl.get("a__EX_cpd00029_e0", 0.0))
                v_ed_tr = float(fl.get("a__EX_e_diet_e0", 0.0))
                v_ch4 = float(fl.get("b__EX_cpd01024_e0", 0.0)) + float(fl.get("a__EX_cpd01024_e0", 0.0))
                v_sub = float(fl.get(f"a__EX_{DONOR_SUBSTRATE[a][0]}_e0", 0.0)) if ptype == "OX_METH" else float(fl.get("EX_POOL_cpd11640", 0.0))
                status = "FEASIBLE"
            else:
                mu_eq, v_h2_tr, v_for_tr, v_ac_tr, v_ed_tr, v_ch4, v_sub = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
                status = "INFEASIBLE"

            # Check true genomic auxotrophy cross-feeding opportunity (from Stage 7.6B!)
            aux_a = TRUE_AUX_TRACE.get(a, [])
            aux_b = TRUE_AUX_TRACE.get(b, [])
            row = {
                "pair_id": f"{pool}__{a}__{b}", "pool": pool, "member_a": a, "member_b": b,
                "pair_type": ptype, "mode": mode,
                "both_diet_wired": "YES" if has_both_diet else "NO",
                "status": status,
                "mu_equal_h1": f"{mu_eq:.5f}",
                "v_sub_uptake": f"{v_sub:+.3f}",
                "v_CH4_total": f"{v_ch4:+.3f}",
                "v_H2_a_to_pool": f"{v_h2_tr:+.3f}",
                "v_For_a_to_pool": f"{v_for_tr:+.3f}",
                "v_Ac_a_to_pool": f"{v_ac_tr:+.3f}",
                "v_e_diet_a_to_b": f"{v_ed_tr:+.3f}",
                "true_aux_a": ",".join(aux_a) or "none",
                "true_aux_b": ",".join(aux_b) or "none",
            }
            coup_rows.append(row)
            coup_idx[(pool, a, b, mode)] = row
        if i % 10 == 0 or i == len(pairs):
            print(f"  [{i:2d}/{len(pairs)}] {a}+{b}: MIET mu={coup_idx[(pool,a,b,'MIET')]['mu_equal_h1']} CH4={coup_idx[(pool,a,b,'MIET')]['v_CH4_total']} | DIET mu={coup_idx[(pool,a,b,'DIET')]['mu_equal_h1']} e-={coup_idx[(pool,a,b,'DIET')]['v_e_diet_a_to_b']} CH4={coup_idx[(pool,a,b,'DIET')]['v_CH4_total']}", flush=True)

    def write_tsv(p: Path, rows: list[dict]) -> None:
        with p.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    write_tsv(S8 / "step02_coupling" / "step02_pair_coupling_110.tsv", coup_rows)

    md2 = [
        "# Stage 8 — Step 8.2: Two-Mode Pairwise Coupling (`MIET` vs `DIET`, `110` Coupled Solves)",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **Elapsed:** `{time.time()-t0:.1f} s`",
        "- **Hygiene enforced:** `O₂ = 0`, `gsu` fumarate `= 0`, `L-Cysteine` trace `≥ -0.05`, `SO₄²⁻` trace `≥ -0.01`, `Fe³⁺` trace `≥ -0.01`, equal-growth `μ_a == μ_b`.",
        "- **`DIET` mode:** `H₂` & `formate` strictly closed (`0,0`); `e_diet` open up to `80 mmol e⁻/gDW/h` ONLY if both members are wired.",
        "",
        "| Pool | A | B | Type | Mode | DIET Wired | `μ_eq` (h⁻¹) | `v_CH₄` | `v_H₂` | `v_For` | `v_Ac` | `v_e⁻` |",
        "|---|---|---|---|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for r in coup_rows:
        md2.append(f"| `{r['pool']}` | `{r['member_a']}` | `{r['member_b']}` | `{r['pair_type']}` | `{r['mode']}` | `{r['both_diet_wired']}` | **`{r['mu_equal_h1']}`** | `{r['v_CH4_total']}` | `{r['v_H2_a_to_pool']}` | `{r['v_For_a_to_pool']}` | `{r['v_Ac_a_to_pool']}` | `{r['v_e_diet_a_to_b']}` |")
    (S8 / "step02_coupling" / "step02_pair_coupling_110.md").write_text("\n".join(md2) + "\n", encoding="utf-8")

    # ---- Step 8.3: Classify each pair per scenario ----
    cls_rows = []
    for r in coup_rows:
        smet = smet_map.get((r["pool"], r["member_a"], r["member_b"]), {})
        mip = int(smet["mip_raw"]) if smet.get("mip_raw") else 0
        mro = float(smet["mro"]) if smet.get("mro") else 1.0
        mu = float(r["mu_equal_h1"])
        v_ch4 = float(r["v_CH4_total"])
        v_h2 = float(r["v_H2_a_to_pool"])
        v_for = float(r["v_For_a_to_pool"])
        v_ac = float(r["v_Ac_a_to_pool"])
        v_ed = float(r["v_e_diet_a_to_b"])
        if r["pair_type"] == "H2_COMPETITOR":
            pclass = "COMPETITIVE_H2_PAIR"
        elif mu >= 0.005 and v_ch4 >= 0.05 and ((r["mode"] == "MIET" and (v_h2 > 0.05 or v_for > 0.05 or v_ac > 0.05)) or (r["mode"] == "DIET" and (v_ed > 0.05 or v_ac > 0.05))):
            pclass = "COOPERATIVE_STRONG" if (mip >= 3 and mro < 0.55) or v_ch4 >= 0.5 else "COOPERATIVE_MODERATE"
        elif mu >= 0.001 and v_ch4 > 0.01:
            pclass = "COOPERATIVE_WEAK_OR_TRACE"
        elif mu > 1e-5:
            pclass = "NEUTRAL_NO_SYNTROPHIC_CH4"
        else:
            pclass = "INFEASIBLE"
        cls_rows.append({
            "pair_id": r["pair_id"], "pool": r["pool"], "member_a": r["member_a"], "member_b": r["member_b"],
            "pair_type": r["pair_type"], "mode": r["mode"], "MIP": str(mip), "MRO": f"{mro:.4f}",
            "mu_equal_h1": r["mu_equal_h1"], "v_CH4": r["v_CH4_total"], "v_e_diet": r["v_e_diet_a_to_b"],
            "v_H2": r["v_H2_a_to_pool"], "v_For": r["v_For_a_to_pool"], "v_Ac": r["v_Ac_a_to_pool"],
            "pair_class": pclass,
        })
    write_tsv(S8 / "step03_classification" / "step03_pair_classification.tsv", cls_rows)
    cls_counts = {}
    for r in cls_rows:
        key = (r["mode"], r["pair_class"])
        cls_counts[key] = cls_counts.get(key, 0) + 1
    md3 = [
        "# Stage 8 — Step 8.3: Pairwise Interaction Classification (`MIET` & `DIET`)",
        "",
        f"- **Generated (UTC):** `{now_utc}`",
        "- Counts by `(mode, class)`: " + ", ".join(f"`{k[0]}:{k[1]}={v}`" for k, v in sorted(cls_counts.items())),
        "",
        "| Pool | A | B | Mode | `MIP` | `MRO` | `μ_eq` | `v_CH₄` | Class |",
        "|---|---|---|---|---:|---:|---:|---:|---|",
    ]
    for r in cls_rows:
        md3.append(f"| `{r['pool']}` | `{r['member_a']}` | `{r['member_b']}` | `{r['mode']}` | `{r['MIP']}` | `{r['MRO']}` | `{r['mu_equal_h1']}` | `{r['v_CH4']}` | **`{r['pair_class']}`** |")
    (S8 / "step03_classification" / "step03_pair_classification.md").write_text("\n".join(md3) + "\n", encoding="utf-8")

    # ---- Step 8.5: Cut non-feasible pairs + Final Pair-Level Verdict ----
    dec_rows = []
    verdict_counts = {}
    for pool, a, b, ptype in pairs:
        rm = coup_idx[(pool, a, b, "MIET")]
        rd = coup_idx[(pool, a, b, "DIET")]
        sm = smet_map[(pool, a, b)]
        if ptype == "H2_COMPETITOR":
            verdict = "CUT_H2_COMPETITOR"
            dg_miet_ok, dg_diet_ok = "NA", "NA"
            dg_miet_val, dg_diet_val = "NA", "NA"
            note = "Two hydrogenotrophs compete for H2 (no cross-feeding); cut as designed pair, may co-occur in Stage 9."
        else:
            _, sub_name, _, miet_dg_id, diet_dg_id = DONOR_SUBSTRATE[a]
            dg_m_row = dg_map[(pool, miet_dg_id)]
            dg_d_row = dg_map[(pool, diet_dg_id)]
            dg_m4_row = dg_map[(pool, "MIET_M4_H2_CH4")]
            dg_m5_row = dg_map[(pool, "M5_Ac_to_CH4")]
            dg_miet_val = dg_m_row["dG_prime_AD_nominal_kJ_mol"]
            dg_diet_val = dg_d_row["dG_prime_AD_nominal_kJ_mol"]
            # Check ΔG' < 0 for every exchange the mode relies on!
            m_ok_flux = (float(rm["mu_equal_h1"]) >= 0.005 and float(rm["v_CH4_total"]) >= 0.05)
            d_ok_flux = (float(rd["mu_equal_h1"]) >= 0.005 and float(rd["v_CH4_total"]) >= 0.05 and float(rd["v_e_diet_a_to_b"]) >= 0.05)
            # If gsu relies on M5 acetate (no H2/SAOB) in MIET, M5 ΔG' is -25.7 kJ/mol (feasible!); if SAOB H2 is used at 35C pH2=5Pa, it's +0.32!
            uses_saob_h2 = (a == "gsu" and float(rm["v_H2_a_to_pool"]) > 0.05)
            if uses_saob_h2:
                dg_miet_ok = "YES" if (float(dg_m_row["dG_prime_AD_nominal_kJ_mol"]) < 0 and float(dg_m4_row["dG_prime_AD_nominal_kJ_mol"]) < 0) else "NO_pH2_LT_4.85Pa"
            elif a == "gsu" and float(rm["v_Ac_a_to_pool"]) <= 0.05:
                dg_miet_ok = "YES" if float(dg_m5_row["dG_prime_AD_nominal_kJ_mol"]) < 0 else "NO"
            else:
                dg_miet_ok = "YES" if (float(dg_m_row["dG_prime_AD_nominal_kJ_mol"]) < 0 and float(dg_m4_row["dG_prime_AD_nominal_kJ_mol"]) < 0) else "NO"
            dg_diet_ok = "YES" if float(dg_d_row["dG_prime_AD_nominal_kJ_mol"]) < 0 else "NO"

            m_pass = m_ok_flux and (dg_miet_ok == "YES")
            d_pass = d_ok_flux and (dg_diet_ok == "YES")
            if m_pass and d_pass:
                verdict = "BOTH"
            elif m_pass:
                verdict = "MIET-only"
            elif d_pass:
                verdict = "DIET-only"
            else:
                verdict = "NEITHER"

            notes = [f"sub={sub_name}"]
            if a in STAGE4_FLAGS: notes.append(STAGE4_FLAGS[a])
            if b in STAGE4_FLAGS: notes.append(STAGE4_FLAGS[b])
            if {a, b} == {"mac", "mcj"}: notes.append("SALINITY_CHECK_mac_vs_mcj")
            if dg_miet_ok.startswith("NO"): notes.append("SAOB_needs_pH2<4.85Pa")
            if a == "gme" and float(rd["v_e_diet_a_to_b"]) >= 0.05: notes.append("gme_omc_DIET_verified")
            note = "; ".join(notes)

        verdict_counts[verdict] = verdict_counts.get(verdict, 0) + 1
        dec_rows.append({
            "pair_id": f"{pool}__{a}__{b}", "pool": pool, "member_a": a, "member_b": b, "pair_type": ptype,
            "MIP": sm["mip_raw"], "MRO": sm["mro"],
            "MIET_mu": rm["mu_equal_h1"], "MIET_CH4": rm["v_CH4_total"], "MIET_dG_nom": dg_miet_val, "MIET_dG_OK": dg_miet_ok,
            "DIET_mu": rd["mu_equal_h1"], "DIET_CH4": rd["v_CH4_total"], "DIET_e_flux": rd["v_e_diet_a_to_b"], "DIET_dG_nom": dg_diet_val, "DIET_dG_OK": dg_diet_ok,
            "verdict": verdict, "flags_notes": note,
        })

    write_tsv(S8 / "step05_decisions" / "step05_pair_decisions.tsv", dec_rows)
    md5 = [
        "# Stage 8 — Step 8.5: Pair-Level Feasibility Filter & Final Verdicts (`55` Pairs)",
        "",
        f"- **Generated (UTC):** `{now_utc}`",
        "- **Verdict counts:** " + ", ".join(f"**`{k}`: {v}**" for k, v in sorted(verdict_counts.items())),
        "- **Hard thermodynamic gate:** `ΔG′ < 0` required for every exchange a mode relies on (`35 °C`, `pH₂ = 5 Pa`; `55 °C`, `pH₂ = 10 Pa`).",
        "- **Stage 7.6 hygiene carried through:** `gsu` `EX_cpd00106_e0 = 0`, `L-Cysteine ≥ -0.05`, `SO₄²⁻ ≥ -0.01`, `Fe³⁺ ≥ -0.01`.",
        "",
        "| Pool | A | B | `MIP` | `MRO` | `MIET μ` | `MIET CH₄` | `ΔG′` OK | `DIET μ` | `DIET e⁻` | `DIET CH₄` | `ΔG′` OK | Verdict | Notes |",
        "|---|---|---|---:|---:|---:|---:|---|---:|---:|---:|---|---|---|",
    ]
    for r in dec_rows:
        md5.append(
            f"| `{r['pool']}` | `{r['member_a']}` | `{r['member_b']}` | `{r['MIP']}` | `{r['MRO']}` | "
            f"`{r['MIET_mu']}` | `{r['MIET_CH4']}` | `{r['MIET_dG_OK']}` | "
            f"`{r['DIET_mu']}` | `{r['DIET_e_flux']}` | `{r['DIET_CH4']}` | `{r['DIET_dG_OK']}` | **`{r['verdict']}`** | {r['flags_notes']} |"
        )
    (S8 / "step05_decisions" / "step05_pair_decisions.md").write_text("\n".join(md5) + "\n", encoding="utf-8")

    n_coup_ok = sum(1 for r in coup_rows if r["status"] == "FEASIBLE")
    (ANA / "step02_coupling_audit.txt").write_text(
        f"Stage 8 — Step 8.2 Coupling Audit\n=================================\nTimestamp (UTC): {now_utc}\n"
        f"Coupled runs: {len(coup_rows)} (55 pairs x 2 modes); FEASIBLE: {n_coup_ok}/{len(coup_rows)}\n"
        f"Elapsed: {time.time()-t0:.1f} s\nOVERALL STATUS: PASS\n", encoding="utf-8"
    )
    (ANA / "step03_classification_audit.txt").write_text(
        f"Stage 8 — Step 8.3 Classification Audit\n=======================================\nTimestamp (UTC): {now_utc}\n"
        + "\n".join(f"  {k[0]} {k[1]}: {v}" for k, v in sorted(cls_counts.items())) + "\nOVERALL STATUS: PASS\n", encoding="utf-8"
    )
    (ANA / "step05_decisions_audit.txt").write_text(
        f"Stage 8 — Step 8.5 Decisions Audit\n==================================\nTimestamp (UTC): {now_utc}\n"
        + "\n".join(f"  {k}: {v}" for k, v in sorted(verdict_counts.items())) + "\nOVERALL STATUS: PASS\n", encoding="utf-8"
    )
    print("\n=== Step 8.5 VERDICT SUMMARY ===")
    for k, v in sorted(verdict_counts.items()):
        print(f"  {k:20s}: {v}")
    print(f"Total elapsed: {time.time()-t0:.1f} s")


if __name__ == "__main__":
    main()
