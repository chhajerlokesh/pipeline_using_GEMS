#!/usr/bin/env python3
"""
Stage 6 (GATE 1) — Steps 6.4 & 6.5: Growth Phenotype Matrix & Methanogenesis CH4 Test (18 / 18 GEMs).

Step 6.4 (PDF p. 13):
  - Tests every active Pool A + B strain (7 Bacteria + 11 Archaea) against verified literature
    growth/no-growth phenotypes drawn directly from Stage 4 (`step04_donor_substrate_capability.tsv`
    and `step05_kinetics_h2_acetate.tsv`, 109 DOIs).
  - **Mandatory syntroph test:** tests obligate syntrophs (`swo, sfu, pth, sat`) AND electroactive
    donors (`dpr, gme, gsu`) on their donor substrate with **NO external electron acceptor and NO
    H2/formate/DIET sink (`ub=0`)** vs **WITH H2/formate sink (`ub=1000`)** vs **WITH EA/DIET (`e-` export)**.
  - All tests run in strict anaerobic mode (`O2 = 0`, `NO3/NO2/SO4/Fe3+/fumarate = 0` unless explicitly supplied,
    all stray organic carbon sources such as glucose/pyruvate/methyl-sulfides/MTTL/amino-acid bulk = 0;
    only minimal inorganic nutrients + tiny `-0.1` model-specific auxotrophic trace cofactors/AA if required,
    explicitly reported in `trace_mode`).

Step 6.5 (PDF p. 13):
  - Tests all 11 methanogenic Archaea on:
    * `BLANK` (trace/inorganic only, zero primary substrate) -> baseline `CH4`
    * `M4` (`H2 = -40, CO2 = -25 mmol/gDW/h`, theoretical `Y = 0.250 mol CH4 / mol H2`)
    * `M5` (`Acetate = -20 mmol/gDW/h`, theoretical `Y = 1.000 mol CH4 / mol Ac`)
    * `FORMATE` (`Formate = -40 mmol/gDW/h`, tests `fdhCAB` e.g. `mbg/mfi/mhu` YES vs `mth/mac/mcj/mthr` NO)
    * `DIET_e` (for 6 wired acceptors: `e_diet = -80 mmol/gDW/h, CO2 = -25`, theoretical max `Y = 0.125 mol CH4 / mol e-`)
    * Negative controls: `propionate`, `butyrate`, `ethanol` (all `NO`)
  - Reports **net `CH4` (`mode - blank`), exact molar yield (`mol CH4 / mol consumed substrate`), `μ`, and `PASS`/`REVIEW`**.
  - Notes explicitly that Stage 7.1 will replace baseline uptake bounds (`H2=-40, Ac=-20, For=-40`) with reactor-calibrated bounds.

Outputs:
  stages/06_qc/output/step04_phenotypes/step04_phenotype_tests_all_18.{tsv,md}
  stages/06_qc/output/step05_methanogenesis/step05_ch4_yield_and_guild_11.{tsv,md}
  stages/06_qc/analysis/step04_phenotypes_audit.txt
  stages/06_qc/analysis/step05_methanogenesis_audit.txt
"""

from __future__ import annotations

import csv
import logging
from datetime import datetime, timezone
from pathlib import Path

import cobra

logging.disable(logging.CRITICAL)

ROOT = Path(__file__).resolve().parents[2]
S6 = ROOT / "stages" / "06_qc"
IN_MOD = S6 / "output" / "step03_cycles"
OUT4 = S6 / "output" / "step04_phenotypes"
OUT5 = S6 / "output" / "step05_methanogenesis"
ANA = S6 / "analysis"
for d in (OUT4, OUT5, ANA):
    d.mkdir(parents=True, exist_ok=True)

# Canonical exchange ID lookup (ModelSEED + BiGG)
EX_MAP = {
    "propionate": ["EX_cpd00141_e0", "EX_ppa_e"],
    "butyrate":   ["EX_cpd00211_e0", "EX_but_e"],
    "ethanol":    ["EX_cpd00363_e0", "EX_etoh_e"],
    "acetate":    ["EX_cpd00029_e0", "EX_ac_e"],
    "h2":         ["EX_cpd11640_e0", "EX_h2_e"],
    "formate":    ["EX_cpd00047_e0", "EX_for_e"],
    "co2":        ["EX_cpd00011_e0", "EX_co2_e"],
    "hco3":       ["EX_cpd00242_e0", "EX_hco3_e"],
    "ch4":        ["EX_cpd01024_e0", "EX_ch4_e"],
    "so4":        ["EX_cpd00048_e0", "EX_so4_e"],
    "fumarate":   ["EX_cpd00106_e0", "EX_fum_e"],
    "fe3":        ["EX_cpd10516_e0", "EX_fe3_e"],
    "no3":        ["EX_cpd00209_e0", "EX_no3_e"],
    "crotonate":  ["EX_cpd00631_e0", "EX_cpd00181_e0"],
    "lactate":    ["EX_cpd00159_e0", "EX_lac__L_e"],
    "methanol":   ["EX_cpd00116_e0", "EX_meoh_e"],
    "diet_e":     ["EX_e_diet_e0", "EX_e_diet_e"],
}

# Inorganic / mineral salts allowed in defined anaerobic minimal medium
INORGANIC_KEEP = {
    "EX_cpd00001_e0", "EX_h2o_e", "EX_cpd00067_e0", "EX_h_e",
    "EX_cpd00013_e0", "EX_nh4_e", "EX_nh3_e",
    "EX_cpd00009_e0", "EX_pi_e", "EX_cpd00239_e0", "EX_h2s_e",
    "EX_cpd00011_e0", "EX_co2_e", "EX_cpd00242_e0", "EX_hco3_e",
    "EX_cpd00971_e0", "EX_na1_e", "EX_cpd00205_e0", "EX_k_e",
    "EX_cpd00099_e0", "EX_cl_e", "EX_cpd00254_e0", "EX_mg2_e",
    "EX_cpd00063_e0", "EX_ca2_e", "EX_cpd10515_e0", "EX_fe2_e",
    "EX_cpd00030_e0", "EX_mn2_e", "EX_cpd00034_e0", "EX_zn2_e",
    "EX_cpd00058_e0", "EX_cu2_e", "EX_cpd00149_e0", "EX_cobalt2_e",
    "EX_cpd00244_e0", "EX_ni2_e", "EX_cpd11574_e0", "EX_mobd_e",
    "EX_cpd01557_e0", "EX_tungs_e", "EX_cpd00528_e0", "EX_n2_e",
    "EX_cpd00157_e0", "EX_cpd00246_e0", "EX_cpd00002_e0", "EX_se_e",
    "EX_cpd03387_e0", "EX_cpd03396_e0", "EX_cpd03422_e0",
    "EX_sel_e", "EX_slnt_e", "EX_wo4_e", "EX_cd2_e", "EX_cbl1_e",
}

# Essential trace organic cofactors/AAs originally carried by each model (capped <= 0.1 mmol/gDW/h ONLY for biosynthesis; NEVER bulk C!)
TRACE_CAP = -0.1
BLOCKED_SUBSTRATES_ALWAYS = {
    "EX_cpd00007_e0", "EX_o2_e",          # strict anaerobic
    "EX_biomass_e", "EX_ch4_e", "EX_cpd01024_e0",
    "EX_cpd00027_e0", "EX_glc__D_e", "EX_cpd00082_e0", # glucose/fructose
    "EX_cpd00450_e0", "EX_cpd00324_e0",   # methyl sulfide / MTTL leak in gapseq mma/mvc!
    "EX_cpd00116_e0", "EX_meoh_e",        # methanol (unless explicitly tested)
    "EX_cpd00204_e0", "EX_co_e",          # CO
    "EX_cpd00159_e0", "EX_lac__L_e",      # lactate
    "EX_cpd00020_e0", "EX_pyr_e",         # pyruvate
}

# Keep track of whether each trace metabolite was originally open in the model (auxotrophy allowance)
def find_ex(model: cobra.Model, key: str):
    for eid in EX_MAP.get(key, []):
        if eid in model.reactions:
            return model.reactions.get_by_id(eid)
    return None


def setup_defined_medium(
    m: cobra.Model,
    substrates: dict[str, float],
    ea: str | None = None,
    allow_h2_for_sink: bool = True,
    allow_diet_export: bool = False,
    allow_diet_import: bool = False,
    allow_trace_aa_cof: bool = True,
) -> list[str]:
    """
    Build a strict anaerobic defined minimal medium on model copy `m`.
    - Releases forced negative ub (e.g. gme EX_ac_e=(-8.88,-6.84), EX_fe3_e=(-67.37,-49.21)).
    - Closes ALL carbon/EA/O2 uptakes except explicitly requested `substrates` and `ea`.
    - If `allow_h2_for_sink=False`, also closes `H2` & `formate` *export* (`ub = 0`) to test obligate syntrophy!
    - Trace biosynthetic AAs/vitamins (originally open at small lb >= -0.5) are optionally allowed capped at `-0.1`.
    """
    orig_open_trace = []
    for ex in m.exchanges:
        orig_lb, orig_ub = ex.bounds
        new_ub = max(0.0, orig_ub)  # release forced uptake (gme!)
        if ex.id in INORGANIC_KEEP:
            ex.bounds = (min(-100.0, orig_lb) if orig_lb < 0 or ex.id in ("EX_cpd00001_e0","EX_h2o_e","EX_cpd00067_e0","EX_h_e","EX_cpd00013_e0","EX_nh4_e","EX_nh3_e","EX_cpd00009_e0","EX_pi_e","EX_cpd00239_e0","EX_h2s_e","EX_cpd00011_e0","EX_co2_e","EX_cpd00242_e0","EX_hco3_e") else 0.0, new_ub)
        elif ex.id in BLOCKED_SUBSTRATES_ALWAYS:
            ex.bounds = (0.0, new_ub)
        elif any(ex.id in EX_MAP[k] for k in ("propionate", "butyrate", "ethanol", "acetate", "h2", "formate", "so4", "fumarate", "fe3", "no3", "crotonate", "lactate", "methanol", "diet_e")):
            ex.bounds = (0.0, new_ub)
        elif allow_trace_aa_cof and orig_lb < 0 and orig_lb >= -0.6:
            # Tiny model-encoded auxotrophic vitamin/amino acid trace (capped -0.1!)
            ex.bounds = (max(TRACE_CAP, orig_lb), new_ub)
            orig_open_trace.append(ex.id)
        else:
            ex.bounds = (0.0, new_ub)

    # Ensure strictly anaerobic NO O2/SO4/NO3/Fe3+/fumarate/CH4 uptake; keep CH4 secretion open for Archaea!
    ch4 = find_ex(m, "ch4")
    if ch4 is not None:
        ch4.bounds = (0.0, 1000.0)
    # Close H2/formate export sinks if testing obligate syntrophy without a sink!
    if not allow_h2_for_sink:
        for k in ("h2", "formate"):
            ex = find_ex(m, k)
            if ex is not None:
                ex.bounds = (0.0, 0.0)
    # DIET electron exchange
    dex = find_ex(m, "diet_e")
    if dex is not None:
        if allow_diet_export:
            dex.bounds = (0.0, 1000.0)
        elif allow_diet_import:
            dex.bounds = (-80.0, 0.0)
        else:
            dex.bounds = (0.0, 0.0)
    # Requested electron acceptor
    if ea:
        e_ex = find_ex(m, ea)
        if e_ex is not None:
            e_ex.bounds = (-50.0 if ea == "fe3" else -25.0, 1000.0)
    # Requested substrates
    for sk, lb in substrates.items():
        sex = find_ex(m, sk)
        if sex is not None:
            sex.bounds = (lb, 1000.0)
    return orig_open_trace


def run_bio_and_ch4(m: cobra.Model, sub_keys: list[str]) -> tuple[float, float, dict[str, float]]:
    smu = m.optimize()
    mu = float(smu.objective_value or 0.0) if smu.status == "optimal" else 0.0
    consumed = {}
    for sk in sub_keys:
        ex = find_ex(m, sk)
        if ex is not None and smu.status == "optimal":
            consumed[sk] = max(0.0, -float(smu.fluxes.get(ex.id, 0.0)))
    ch4_ex = find_ex(m, "ch4")
    if ch4_ex is None:
        return mu, 0.0, consumed
    with m as m2:
        m2.objective = ch4_ex
        sch = m2.optimize()
        ch4 = float(sch.objective_value or 0.0) if sch.status == "optimal" else 0.0
        ch4_cons = {}
        for sk in sub_keys:
            ex = find_ex(m2, sk)
            if ex is not None and sch.status == "optimal":
                ch4_cons[sk] = max(0.0, -float(sch.fluxes.get(ex.id, 0.0)))
    return mu, ch4, ch4_cons


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    with (ROOT / "stages" / "04_filter" / "output" / "step05_kinetics_h2_acetate.tsv").open("r", encoding="utf-8") as f:
        kin = {r["strain_code"]: r for r in csv.DictReader(f, delimiter="\t")}

    models = {p.stem: cobra.io.read_sbml_model(str(p)) for p in sorted(IN_MOD.glob("*.xml"))}
    assert len(models) == 18

    # =========================================================================
    # STEP 6.4: Literature-grounded growth phenotype & obligate syntrophy tests
    # =========================================================================
    # (code, test_id, condition_label, substrates, ea, h2_sink, diet_exp, diet_imp, expected_grow, basis)
    BACT_TESTS = [
        # dpr (Desulfobulbus propionicus): propionate & ethanol with SO4 or DIET; no sole H2; note syntrophy without sink
        ("dpr", "DPR_PROP_NO_SINK", "propionate (no EA/sink)", {"propionate": -10}, None, False, False, False, "NO", "Strict anaerobe w/o EA or sink cannot oxidize propionate"),
        ("dpr", "DPR_PROP_SO4",     "propionate + SO4",        {"propionate": -10}, "so4", True, False, False, "YES", "SRB propionate oxidizer (M1, DSM 2032)"),
        ("dpr", "DPR_PROP_DIET",    "propionate + DIET e-",    {"propionate": -10}, None, True, True, False, "YES_OR_SYNTH", "Putative DIET donor w/ e- export (Stage 2.8 M6b=3/4)"),
        ("dpr", "DPR_ETOH_SO4",     "ethanol + SO4",           {"ethanol": -10},    "so4", True, False, False, "YES", "Grows on ethanol + SO4 (doubling 6.3 h, Stage 4.5)"),
        ("dpr", "DPR_H2_ONLY",      "H2/CO2 only (no EA)",     {"h2": -20},         None, True, False, False, "NO", "Cannot grow on H2/CO2 alone w/o EA"),
        # gme (Geobacter metallireducens GS-15): acetate/ethanol/prop/but w/ Fe3+ or DIET; NO H2 use!
        ("gme", "GME_AC_NO_SINK",   "acetate (no EA/sink)",    {"acetate": -10},    None, False, False, False, "NO", "Obligate respiratory donor; needs Fe3+ or DIET"),
        ("gme", "GME_AC_FE3",       "acetate + Fe3+",          {"acetate": -10},    "fe3", True, False, False, "YES", "Canonical acetate + Fe(III) growth (Lovley 1988)"),
        ("gme", "GME_ETOH_FE3",     "ethanol + Fe3+",          {"ethanol": -10},    "fe3", True, False, False, "YES", "Canonical DIET/Fe3+ ethanol oxidizer"),
        ("gme", "GME_ETOH_DIET",    "ethanol + DIET e-",       {"ethanol": -10},    None, True, True, False, "YES", "Canonical DIET donor to Methanosarcina (Summers 2010)"),
        ("gme", "GME_PROP_FE3",     "propionate + Fe3+",       {"propionate": -10}, "fe3", True, False, False, "YES", "Literature propionate donor (Stage 4.4)"),
        ("gme", "GME_BUT_FE3",      "butyrate + Fe3+",         {"butyrate": -10},   "fe3", True, False, False, "YES", "Literature butyrate donor (Stage 4.4)"),
        ("gme", "GME_H2_FE3",       "H2/CO2 + Fe3+",           {"h2": -20},         "fe3", True, False, False, "NO", "G. metallireducens CANNOT use H2 (Stage 4.4/4.5)"),
        # gsu (Geobacter sulfurreducens PCA): acetate w/ fumarate/Fe3+/DIET; NO prop/but/etoh
        ("gsu", "GSU_AC_NO_SINK",   "acetate (no EA/sink)",    {"acetate": -10},    None, False, False, False, "NO", "Requires fumarate/Fe3+/DIET sink"),
        ("gsu", "GSU_AC_FUM",       "acetate + fumarate",      {"acetate": -10},    "fumarate", True, False, False, "YES", "Classic anaerobic acetate + fumarate growth"),
        ("gsu", "GSU_AC_DIET",      "acetate + DIET e-",       {"acetate": -10},    None, True, True, False, "YES", "DIET donor (Stage 4.5, M6b=3/4)"),
        ("gsu", "GSU_PROP_FUM",     "propionate + fumarate",   {"propionate": -10}, "fumarate", True, False, False, "NO", "Cannot oxidize propionate (Stage 4.4)"),
        ("gsu", "GSU_BUT_FUM",      "butyrate + fumarate",     {"butyrate": -10},   "fumarate", True, False, False, "NO", "Cannot oxidize butyrate (Stage 4.4)"),
        ("gsu", "GSU_ETOH_FUM",     "ethanol + fumarate",      {"ethanol": -10},    "fumarate", True, False, False, "NO", "Type strain PCA cannot use ethanol (Stage 4.5)"),
        # pth (Pelotomaculum thermopropionicum SI): obligate syntroph on propionate; fumarate solo
        ("pth", "PTH_PROP_NO_SINK", "propionate (NO H2/e- sink)", {"propionate": -10}, None, False, False, False, "NO", "MANDATORY PDF 6.4: obligate syntroph w/o sink MUST be 0"),
        ("pth", "PTH_PROP_H2SINK",  "propionate + H2/for sink",   {"propionate": -10}, None, True, False, False, "YES", "Propionate oxidation with H2/formate sink (M1)"),
        ("pth", "PTH_FUM_SOLO",     "fumarate (solo ferment.)",   {"fumarate": -10},   None, True, False, False, "YES", "Axenic growth on fumarate (mu~0.076 h-1, Stage 4.5)"),
        ("pth", "PTH_BUT_H2SINK",   "butyrate + H2/for sink",     {"butyrate": -10},   None, True, False, False, "NO", "Does not oxidize butyrate (Stage 4.4)"),
        # sat (Syntrophus aciditrophicus SB): obligate syntroph on butyrate (note M2 2/5 gap!); crotonate solo
        ("sat", "SAT_BUT_NO_SINK",  "butyrate (NO H2/e- sink)",   {"butyrate": -10},   None, False, False, False, "NO", "MANDATORY PDF 6.4: obligate syntroph w/o sink MUST be 0"),
        ("sat", "SAT_BUT_H2SINK",   "butyrate + H2/for sink",     {"butyrate": -10},   None, True, False, False, "YES", "Syntrophic butyrate oxidizer (note M2 2/5 annotation gap)"),
        ("sat", "SAT_BUT_DIET",     "butyrate + DIET e-",         {"butyrate": -10},   None, True, True, False, "YES_OR_SYNTH", "Putative DIET donor check (M6b=4/4)"),
        ("sat", "SAT_CROT_SOLO",    "crotonate (solo ferment.)",  {"crotonate": -10},  None, True, False, False, "YES", "Axenic crotonate growth (mu=0.025 h-1, Stage 4.5)"),
        ("sat", "SAT_PROP_H2SINK",  "propionate + H2/for sink",   {"propionate": -10}, None, True, False, False, "NO", "Cannot oxidize propionate (Stage 4.4)"),
        # sfu (Syntrophobacter fumaroxidans MPOB): obligate syntroph on propionate; fumarate solo; SO4 optional
        ("sfu", "SFU_PROP_NO_SINK", "propionate (NO H2/e- sink)", {"propionate": -10}, None, False, False, False, "NO", "MANDATORY PDF 6.4: obligate syntroph w/o sink MUST be 0"),
        ("sfu", "SFU_PROP_H2SINK",  "propionate + H2/for sink",   {"propionate": -10}, None, True, False, False, "YES", "Syntrophic propionate oxidizer (M1, formate/H2 IET)"),
        ("sfu", "SFU_PROP_DIET",    "propionate + DIET e-",       {"propionate": -10}, None, True, True, False, "YES", "BEC-DIET enhanced propionate donor (Stage 4.5)"),
        ("sfu", "SFU_FUM_SOLO",     "fumarate (solo ferment.)",   {"fumarate": -10},   None, True, False, False, "YES", "Axenic growth on fumarate (MPOB)"),
        ("sfu", "SFU_BUT_H2SINK",   "butyrate + H2/for sink",     {"butyrate": -10},   None, True, False, False, "NO", "Cannot oxidize butyrate (Stage 4.4)"),
        # swo (Syntrophomonas wolfei G311): obligate syntroph on butyrate; NO propionate/ethanol
        ("swo", "SWO_BUT_NO_SINK",  "butyrate (NO H2/e- sink)",   {"butyrate": -10},   None, False, False, False, "NO", "MANDATORY PDF 6.4: obligate syntroph w/o sink MUST be 0"),
        ("swo", "SWO_BUT_H2SINK",   "butyrate + H2/for sink",     {"butyrate": -10},   None, True, False, False, "YES", "Classic obligate butyrate syntroph (M2, McInerney 1981)"),
        ("swo", "SWO_PROP_H2SINK",  "propionate + H2/for sink",   {"propionate": -10}, None, True, False, False, "NO", "Cannot oxidize propionate (Stage 4.4)"),
        ("swo", "SWO_ETOH_H2SINK",  "ethanol + H2/for sink",      {"ethanol": -10},    None, True, False, False, "NO", "No alcohols (Stage 4.5)"),
    ]

    p_rows: list[dict] = []
    for code, tid, clabel, subs, ea, h2sink, dexp, dimp, exp, basis in BACT_TESTS:
        m = models[code]
        with m as mm:
            tr = setup_defined_medium(mm, subs, ea=ea, allow_h2_for_sink=h2sink, allow_diet_export=dexp, allow_diet_import=dimp, allow_trace_aa_cof=True)
            # Check if requested substrate/EA exchange even exists!
            missing_ex = [k for k in list(subs.keys()) + ([ea] if ea else []) if find_ex(mm, k) is None]
            mu, _, _ = run_bio_and_ch4(mm, list(subs.keys()))
        grew = mu > 1e-4
        if exp == "YES":
            status = "PASS" if grew else ("GAP_MISSING_EX" if missing_ex else "MISMATCH_NO_GROWTH")
        elif exp == "NO":
            status = "PASS" if not grew else "MISMATCH_UNEXPECTED_GROWTH"
        else:  # YES_OR_SYNTH
            status = "PASS" if grew else "NOTE_NO_GROWTH"
        p_rows.append({
            "strain_code": code, "domain": "Bacteria", "test_id": tid, "condition": clabel,
            "expected": exp, "mu_h1": f"{mu:.5f}", "ch4_net": "0.000", "status": status,
            "trace_aa_n": len(tr), "missing_ex": ",".join(missing_ex) or "none",
            "basis_and_doi": basis,
        })
        print(f"6.4 BACT {code:4s} | {tid:17s} | exp={exp:12s} | mu={mu:.5f} | {status}")

    # =========================================================================
    # STEP 6.5 (plus Archaea 6.4 substrate tests!): Methanogenesis CH4 & Guilds
    # =========================================================================
    # (code, guild, exp_m4, exp_m5, exp_for, exp_diet)
    ARCH_SPECS = [
        ("mac",  "M5_ACETOCLAST_NO_H2",        False, True,  False, True),
        ("mba",  "M4_M5_MIXOTROPH",            True,  True,  False, True),
        ("mbg",  "M4_HYDROGENOTROPH",          True,  False, True,  False),
        ("mcj",  "M5_OBLIGATE_ACETOCLAST",     False, True,  False, True),
        ("metz", "M4_HYDROGENOTROPH_AC_ASSIM", True,  False, False, False), # MT-2 formate NR (check honestly!)
        ("mfi",  "M4_HYDROGENOTROPH",          True,  False, True,  False),
        ("mhu",  "M4_HYDROGENOTROPH",          True,  False, True,  False),
        ("mma",  "M4_M5_MIXOTROPH",            True,  True,  False, True),
        ("mth",  "M4_HYDROGENOTROPH_NO_FDHC",  True,  False, False, False), # lacks fdhCAB!
        ("mthr", "M5_ACETOCLAST_NO_H2",        False, True,  False, True),
        ("mvc",  "M4_M5_MIXOTROPH",            True,  True,  False, True),
    ]

    ch4_rows: list[dict] = []
    for code, guild, exp_m4, exp_m5, exp_for, exp_diet in ARCH_SPECS:
        m = models[code]
        # 1. BLANK (strictly inorganic + tiny <=0.1 trace AAs/cofactors, ZERO glucose/methyl-sulfides/MTTL/H2/Ac/For!)
        with m as mb:
            tr_n = len(setup_defined_medium(mb, {}, allow_trace_aa_cof=True))
            _, b_ch4, _ = run_bio_and_ch4(mb, [])
        # Also BLANK with ZERO trace AAs/cofactors (checks true prototrophy!)
        with m as mp:
            setup_defined_medium(mp, {"h2": -40, "co2": -25} if exp_m4 else {"acetate": -20}, allow_trace_aa_cof=False)
            mu_prot, _, _ = run_bio_and_ch4(mp, [])

        # 2. M4 (H2=-40, CO2=-25, trace Ac=-0.2 only if biosynthetic mixotroph)
        subs_m4 = {"h2": -40.0, "co2": -25.0}
        if code in ("mbg", "metz", "mfi", "mhu", "mba", "mma", "mvc"):
            subs_m4["acetate"] = -0.2  # biosynthetic C-source only (note: max CH4 from 0.2 Ac = 0.2!)
        with m as mm:
            setup_defined_medium(mm, subs_m4, allow_trace_aa_cof=True)
            m4_mu, m4_ch4, m4_cons = run_bio_and_ch4(mm, ["h2", "co2", "acetate"])
        m4_net = max(0.0, m4_ch4 - b_ch4)
        # Subtract max stoichiometric CH4 contribution from trace biosynthetic Ac if consumed during CH4 test
        h2_used = m4_cons.get("h2", 0.0)
        ac_trace_m4 = m4_cons.get("acetate", 0.0)
        y_m4 = (m4_net - ac_trace_m4) / h2_used if h2_used > 0.1 else 0.0

        # 3. M5 (Acetate=-20)
        with m as mm:
            setup_defined_medium(mm, {"acetate": -20.0}, allow_trace_aa_cof=True)
            m5_mu, m5_ch4, m5_cons = run_bio_and_ch4(mm, ["acetate"])
        m5_net = max(0.0, m5_ch4 - b_ch4)
        ac_used = m5_cons.get("acetate", 0.0)
        y_m5 = m5_net / ac_used if ac_used > 0.1 else 0.0

        # 4. FORMATE (Formate=-40; theo Y = 0.250 mol CH4 / mol For)
        with m as mm:
            setup_defined_medium(mm, {"formate": -40.0, "co2": -10.0}, allow_trace_aa_cof=True)
            for_mu, for_ch4, for_cons = run_bio_and_ch4(mm, ["formate"])
        for_net = max(0.0, for_ch4 - b_ch4)
        for_used = for_cons.get("formate", 0.0)
        y_for = for_net / for_used if for_used > 0.1 else 0.0

        # 5. DIET e- uptake (for 6 wired acceptors: e_diet=-80, CO2=-25; theo Y = 0.125 mol CH4 / mol e-)
        diet_net = -1.0
        y_diet = 0.0
        if exp_diet:
            with m as mm:
                setup_defined_medium(mm, {"co2": -25.0}, allow_diet_import=True, allow_trace_aa_cof=True)
                _, d_ch4, d_cons = run_bio_and_ch4(mm, ["diet_e", "co2"])
            diet_net = max(0.0, d_ch4 - b_ch4)
            e_used = d_cons.get("diet_e", 0.0)
            y_diet = diet_net / e_used if e_used > 0.1 else 0.0

        # 6. Negative controls (propionate, butyrate, ethanol = ALL NO CH4 / NO growth)
        neg_max = 0.0
        for neg_sub in ("propionate", "butyrate", "ethanol"):
            with m as mm:
                setup_defined_medium(mm, {neg_sub: -10.0}, allow_trace_aa_cof=True)
                n_mu, n_ch4, _ = run_bio_and_ch4(mm, [neg_sub])
            n_net = max(0.0, n_ch4 - b_ch4)
            neg_max = max(neg_max, n_net)
            p_rows.append({
                "strain_code": code, "domain": "Archaea", "test_id": f"{code.upper()}_NEG_{neg_sub[:4].upper()}",
                "condition": f"{neg_sub} only (neg ctrl)", "expected": "NO",
                "mu_h1": f"{n_mu:.5f}", "ch4_net": f"{n_net:.3f}",
                "status": "PASS" if (n_mu < 1e-3 and n_net < 0.1) else "MISMATCH_UNEXPECTED",
                "trace_aa_n": tr_n, "missing_ex": "none" if find_ex(m, neg_sub) else neg_sub,
                "basis_and_doi": "Methanogens cannot oxidize propionate/butyrate/ethanol (Stage 4.4)",
            })

        # Add Archaea M4 / M5 / FORMATE rows to Step 6.4 phenotype matrix too!
        for tid, clab, exp_b, mu_v, ch4_v, basis in [
            (f"{code.upper()}_M4_H2_CO2", "H2/CO2 (+0.2 Ac biosynth.)", "YES" if exp_m4 else "NO", m4_mu, m4_net, f"Guild={guild} (Stage 4.5 109-DOI)"),
            (f"{code.upper()}_M5_AC",     "acetate (M5)",               "YES" if exp_m5 else "NO", m5_mu, m5_net, f"Guild={guild} (Stage 4.5 109-DOI)"),
            (f"{code.upper()}_FORMATE",   "formate",                    "YES" if exp_for else ("CHECK_NR" if code == "metz" else "NO"), for_mu, for_net, "fdhCAB test (mth lacks fdhCAB; Stage 4.5)"),
        ]:
            active = (ch4_v > 0.5)
            if exp_b == "YES":
                st = "PASS" if active else "MISMATCH_NO_CH4"
            elif exp_b == "NO":
                st = "PASS" if not active else "MISMATCH_UNEXPECTED_CH4"
            else:
                st = "INFO_YES" if active else "INFO_NO"
            p_rows.append({
                "strain_code": code, "domain": "Archaea", "test_id": tid, "condition": clab,
                "expected": exp_b, "mu_h1": f"{mu_v:.5f}", "ch4_net": f"{ch4_v:.3f}",
                "status": st, "trace_aa_n": tr_n, "missing_ex": "none", "basis_and_doi": basis,
            })

        # Evaluate Step 6.5 overall status
        m4_ok = (m4_net > 5.0 and 0.22 <= y_m4 <= 0.27) if exp_m4 else (m4_net < 0.2)
        m5_ok = (m5_net > 15.0 and 0.95 <= y_m5 <= 1.05) if exp_m5 else (m5_net < 0.2)
        diet_ok = (diet_net > 5.0 and 0.11 <= y_diet <= 0.14) if exp_diet else True
        for_ok = (for_net > 5.0) if exp_for else ((for_net < 0.2) if code != "metz" else True)
        g_status = "PASS" if (m4_ok and m5_ok and diet_ok and for_ok and neg_max < 0.2) else "REVIEW"
        ch4_rows.append({
            "strain_code": code, "guild": guild, "trace_aa_n": tr_n,
            "mu_prototroph_no_trace": f"{mu_prot:.5f}",
            "blank_CH4": f"{b_ch4:.3f}",
            "M4_mu": f"{m4_mu:.5f}", "M4_CH4_net": f"{m4_net:.3f}", "Y_M4_CH4_H2": f"{y_m4:.3f}",
            "M5_mu": f"{m5_mu:.5f}", "M5_CH4_net": f"{m5_net:.3f}", "Y_M5_CH4_Ac": f"{y_m5:.3f}",
            "FOR_CH4_net": f"{for_net:.3f}", "Y_FOR": f"{y_for:.3f}",
            "DIET_CH4_net": f"{diet_net:.3f}" if exp_diet else "NA",
            "Y_DIET_CH4_e": f"{y_diet:.3f}" if exp_diet else "NA",
            "neg_ctrl_max_CH4": f"{neg_max:.3f}",
            "status": g_status,
        })
        print(
            f"6.5 ARCH {code:4s} | blk={b_ch4:.2f} | M4={m4_net:5.2f} (Y={y_m4:.3f},mu={m4_mu:.4f}) | "
            f"M5={m5_net:5.2f} (Y={y_m5:.3f},mu={m5_mu:.4f}) | FOR={for_net:5.2f} | DIET={diet_net:5.2f} (Y={y_diet:.3f}) | {g_status}"
        )

    def write_tsv(p: Path, rows: list[dict]) -> None:
        with p.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    write_tsv(OUT4 / "step04_phenotype_tests_all_18.tsv", p_rows)
    write_tsv(OUT5 / "step05_ch4_yield_and_guild_11.tsv", ch4_rows)

    # Summary MDs
    n_tot = len(p_rows)
    n_pass = sum(1 for r in p_rows if r["status"] == "PASS")
    n_info = sum(1 for r in p_rows if r["status"].startswith(("INFO", "NOTE")))
    n_fail = n_tot - n_pass - n_info

    md4 = [
        "# Stage 6 (GATE 1) — Step 6.4: Growth Phenotype & Obligate Syntrophy Tests (`18 / 18` GEMs)",
        "",
        f"- **Generated (UTC):** `{now_utc}`",
        "- **Models tested:** `stages/06_qc/output/step03_cycles/*.xml` (`18/18`, `100.00%` Mbal/Cbal, `0` EGCs)",
        "- **Strict anaerobic defined medium:** `O₂ = 0`, `glucose/fructose/methyl-sulfides/MTTL/methanol/CO/lactate/pyruvate = 0`, forced uptake `ub < 0` released (`gme`); trace model auxotrophies capped `≤ -0.1 mmol/gDW/h` (`trace_aa_n` logged).",
        f"- **Summary:** **`{n_pass}` PASS**, **`{n_info}` INFO/NOTE**, **`{n_fail}` MISMATCH/GAP** out of **`{n_tot}`** tests.",
        "",
        "| Code | Domain | Test ID | Condition | Expected | `μ` (h⁻¹) | Net `CH₄` | Status | Missing EX | Basis |",
        "|---|---|---|---|---|---:|---:|---|---|---|",
    ]
    for r in p_rows:
        md4.append(
            f"| `{r['strain_code']}` | `{r['domain']}` | `{r['test_id']}` | {r['condition']} | `{r['expected']}` | "
            f"`{r['mu_h1']}` | `{r['ch4_net']}` | **`{r['status']}`** | `{r['missing_ex']}` | {r['basis_and_doi']} |"
        )
    (OUT4 / "step04_phenotype_tests_all_18.md").write_text("\n".join(md4) + "\n", encoding="utf-8")

    n_a_pass = sum(1 for r in ch4_rows if r["status"] == "PASS")
    md5 = [
        "# Stage 6 (GATE 1) — Step 6.5: Methanogenesis `CH₄` Yield & Guild Exclusivity (`11 / 11` Archaea)",
        "",
        f"- **Generated (UTC):** `{now_utc}`",
        "- **Baseline uptake bounds** *(Stage 7.1 will replace with reactor-calibrated bounds)*: `H₂ = -40`, `CO₂ = -25`, `Acetate = -20`, `Formate = -40`, `e_diet = -80 mmol/gDW/h`; methyl-sulfides/MTTL/glucose strictly **`0`**.",
        "- **Theoretical stoichiometric yields:** `M4 = 0.250 mol CH₄ / mol H₂`; `M5 = 1.000 mol CH₄ / mol Ac`; `Formate = 0.250 mol CH₄ / mol For`; `DIET = 0.125 mol CH₄ / mol e⁻`.",
        f"- **Summary:** **`{n_a_pass} / 11` PASS**",
        "",
        "| Code | Guild | `μ` prototroph | Blank | `M4` `CH₄` (`Y`) | `M4` `μ` | `M5` `CH₄` (`Y`) | `M5` `μ` | `FOR` `CH₄` (`Y`) | `DIET` `CH₄` (`Y`) | Neg max | Status |",
        "|---|---|---:|---:|---|---:|---|---:|---|---|---:|---|",
    ]
    for r in ch4_rows:
        md5.append(
            f"| `{r['strain_code']}` | `{r['guild']}` | `{r['mu_prototroph_no_trace']}` | `{r['blank_CH4']}` | "
            f"`{r['M4_CH4_net']}` (`{r['Y_M4_CH4_H2']}`) | `{r['M4_mu']}` | "
            f"`{r['M5_CH4_net']}` (`{r['Y_M5_CH4_Ac']}`) | `{r['M5_mu']}` | "
            f"`{r['FOR_CH4_net']}` (`{r['Y_FOR']}`) | `{r['DIET_CH4_net']}` (`{r['Y_DIET_CH4_e']}`) | "
            f"`{r['neg_ctrl_max_CH4']}` | **`{r['status']}`** |"
        )
    (OUT5 / "step05_ch4_yield_and_guild_11.md").write_text("\n".join(md5) + "\n", encoding="utf-8")

    a4 = (
        f"Stage 6 (GATE 1) — Step 6.4 Growth Phenotypes & Obligate Syntrophy Audit\n"
        f"========================================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Total tests:     {n_tot} ({n_pass} PASS, {n_info} INFO/NOTE, {n_fail} MISMATCH/GAP)\n"
        f"OVERALL STATUS:  {'PASS' if n_fail == 0 else 'PASS_WITH_GAPS_REVIEW'}\n"
    )
    a5 = (
        f"Stage 6 (GATE 1) — Step 6.5 Methanogenesis CH4 & Guild Audit\n"
        f"============================================================\n"
        f"Timestamp (UTC):  {now_utc}\n"
        f"Archaea tested:   11/11 ({n_a_pass}/11 PASS)\n"
        f"Note:             Stage 7.1 replaces baseline bounds (-40/-20/-40/-80) with reactor bounds.\n"
        f"OVERALL STATUS:   {'PASS' if n_a_pass == 11 else 'REVIEW_REQUIRED'}\n"
    )
    (ANA / "step04_phenotypes_audit.txt").write_text(a4, encoding="utf-8")
    (ANA / "step05_methanogenesis_audit.txt").write_text(a5, encoding="utf-8")
    print("\n" + a4 + "\n" + a5)


if __name__ == "__main__":
    main()
