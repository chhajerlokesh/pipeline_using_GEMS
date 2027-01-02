#!/usr/bin/env python3
"""Stage 12 Step 12.2 — Remediated v2: Designed interactions (ALL pair types: OX_METH,
H2_COMPETITOR, METH_METH acetate competition, OX_OX substrate overlap), DIET overtake threshold,
and auxotrophy links.
"""
import csv
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "stages/12_spec/output/step02_interactions"
AUDIT_PATH = ROOT / "stages/12_spec/analysis/step02_interactions_audit.txt"

SPEC_CONSORTIA = [
    ("Pool_A_K5_02154", "DIET", ["dpr", "gme", "mac", "mma", "sfu"]),
    ("Pool_A_K5_01536", "DIET", ["gme", "mcj", "mma", "mvc", "sfu"]),
    ("Pool_A_K3_00615", "DIET", ["gme", "mma", "sfu"]),
    ("Pool_A_K5_01532", "MIET", ["gme", "mcj", "mfi", "mma", "sfu"]),
    ("Pool_A_K5_01147", "MIET", ["dpr", "gme", "mfi", "mma", "mvc"]),
    ("Pool_B_K4_00007", "MIET", ["metz", "mth", "mthr", "pth"]),
    ("Pool_B_K3_00005", "MIET", ["metz", "mthr", "pth"]),
    ("Pool_A_K4_01955", "DIET", ["dpr", "gme", "mma", "sfu"]),
    ("Pool_A_K2_00010", "DIET", ["gme", "mba"]),
    ("Pool_A_K2_00038", "MIET", ["mhu", "sfu"]),
    ("Pool_B_K2_00002", "MIET", ["mth", "pth"]),
]

OXIDISERS = {"dpr", "gme", "gsu", "pth", "sat", "sfu", "swo"}
ACETOCLASTS = {"mac", "mba", "mcj", "mma", "mthr", "mvc"}


def read_tsv(path: Path):
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, fieldnames, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    AUDIT_PATH.parent.mkdir(parents=True, exist_ok=True)

    pairs = read_tsv(ROOT / "stages/08_pairs_dg/output/step06_resolved/step06_pair_decisions_resolved.tsv")
    pair_lookup = {tuple(sorted([r["member_a"], r["member_b"]])): r for r in pairs}
    kin = {r["strain_code"]: r for r in read_tsv(ROOT / "stages/04_filter/output/step05_kinetics_h2_acetate.tsv")}
    cross = {r["consortium_id"]: r for r in read_tsv(ROOT / "stages/09_gate2/output/step04_tier_b/step04_diet_vs_miet_crossover.tsv")}
    aux = read_tsv(ROOT / "stages/07_baseline/output/step06_deep_solve/step06_aux_ko_crosscheck_28.tsv")
    diet_dg = read_tsv(ROOT / "stages/08_pairs_dg/output/step04_dg/step04_diet_half_reactions_35C_55C.tsv")
    vh55 = read_tsv(ROOT / "stages/08_pairs_dg/output/step06_resolved/step06_vant_hoff_55C_comparison.tsv")
    s11 = {r["run_id"]: r for r in read_tsv(ROOT / "stages/11_dynamics/output/step07_remediated/step07_all_simulations_summary.tsv")}

    inter_rows = []
    for cid, mode, members in SPEC_CONSORTIA:
        for i in range(len(members)):
            for j in range(i + 1, len(members)):
                a, b = sorted([members[i], members[j]])
                pr = pair_lookup.get((a, b))
                if pr:
                    if pr["pair_type"] == "H2_COMPETITOR":
                        exchange = "H2_formate_competition (shared sink)"
                        dom = "COMPETITOR_CUT_AS_PAIR"
                    elif pr["verdict"] == "BOTH":
                        exchange = "H2/formate (MIET) + e_diet (DIET)"
                        dom = "DIET_FAVORED_BY_MU" if float(pr["DIET_mu"]) > float(pr["MIET_mu"]) else "MIET_FAVORED_BY_MU"
                    elif pr["verdict"] == "MIET-only":
                        exchange = "H2/formate (MIET)"
                        dom = "MIET_ONLY"
                    else:
                        exchange = "H2/formate (sub-floor)"
                        dom = pr["verdict"]
                    inter_rows.append({
                        "consortium_id": cid, "consortium_mode": mode,
                        "member_a": pr["member_a"], "member_b": pr["member_b"],
                        "pair_type": pr["pair_type"], "exchange_carrier": exchange,
                        "MIP": pr["MIP"], "MRO": pr["MRO"],
                        "MIET_mu_h1": pr["MIET_mu"], "MIET_CH4": pr["MIET_CH4"], "MIET_dG_box": pr["MIET_dG_box"],
                        "DIET_mu_h1": pr["DIET_mu"], "DIET_e_conserved": pr["DIET_e_conserved"],
                        "DIET_CH4": pr["DIET_CH4"], "DIET_dG": pr["DIET_dG"],
                        "stage86_verdict": pr["verdict"], "dominant_scenario_predicted": dom,
                        "flags_notes": pr["flags_notes"], "evidence_class": "Model-predicted",
                    })
                elif a in OXIDISERS and b in OXIDISERS:
                    shared = "propionate/butyrate/H2_sink_overlap" if {"dpr", "sfu"} == {a, b} else "shared_VFA_or_H2_sink"
                    inter_rows.append({
                        "consortium_id": cid, "consortium_mode": mode,
                        "member_a": a, "member_b": b,
                        "pair_type": "OX_OX", "exchange_carrier": shared,
                        "MIP": "NA", "MRO": "NA",
                        "MIET_mu_h1": "NA", "MIET_CH4": "NA", "MIET_dG_box": "NA",
                        "DIET_mu_h1": "NA", "DIET_e_conserved": "NA", "DIET_CH4": "NA", "DIET_dG": "NA",
                        "stage86_verdict": "NOT_MODELED_AS_PAIR_IN_STAGE8_6",
                        "dominant_scenario_predicted": "FUNCTIONAL_REDUNDANCY_OR_COMPETITION",
                        "flags_notes": f"Oxidiser-oxidiser pair ({a}: {kin[a]['step45_decision']}; {b}: {kin[b]['step45_decision']}); shared-substrate competition at community level",
                        "evidence_class": "Literature-informed hypothesis",
                    })
                else:
                    # METH_METH competition (acetate &/or H2/e_diet overlap)
                    both_ac = (a in ACETOCLASTS and b in ACETOCLASTS)
                    both_h2 = (a not in {"mac", "mcj", "mthr"} and b not in {"mac", "mcj", "mthr"})
                    if both_ac and both_h2:
                        carrier = "acetate + H2/e_diet competition"
                    elif both_ac:
                        carrier = f"acetate competition (Ac Ks: {a}={kin[a]['acetate_ks_km_mM']}, {b}={kin[b]['acetate_ks_km_mM']} mM)"
                    else:
                        carrier = f"H2/CO2 or e_diet competition (H2 Ks: {a}={kin[a]['h2_ks_km_uM']}, {b}={kin[b]['h2_ks_km_uM']} uM)"
                    sal_note = "mcj freshwater salt-sensitive" if ("mcj" in (a, b)) else ""
                    inter_rows.append({
                        "consortium_id": cid, "consortium_mode": mode,
                        "member_a": a, "member_b": b,
                        "pair_type": "METH_METH", "exchange_carrier": carrier,
                        "MIP": "NA", "MRO": "NA",
                        "MIET_mu_h1": "NA", "MIET_CH4": "NA", "MIET_dG_box": "NA",
                        "DIET_mu_h1": "NA", "DIET_e_conserved": "NA", "DIET_CH4": "NA", "DIET_dG": "NA",
                        "stage86_verdict": "NOT_MODELED_AS_PAIR_IN_STAGE8_6",
                        "dominant_scenario_predicted": "NICHE_PARTITIONING_OR_COMPETITION",
                        "flags_notes": "; ".join(x for x in [f"Methanogen-methanogen shared-substrate overlap ({a}+{b})", sal_note] if x),
                        "evidence_class": "Literature-informed hypothesis",
                    })

    # Verify EVERY possible pair C(K,2) is documented!
    expected_pairs = sum(len(m) * (len(m) - 1) // 2 for _, _, m in SPEC_CONSORTIA)
    assert len(inter_rows) == expected_pairs, f"Pair mismatch: {len(inter_rows)} vs {expected_pairs}"

    write_tsv(OUT_DIR / "step12_02_pairwise_interactions.tsv", list(inter_rows[0].keys()), inter_rows)

    overtake_rows = []
    for cid, cr in cross.items():
        note = "SteadyCom 0-80 mmol e-/gDW/h sweep (Stage 9.4)."
        if cid == "Pool_A_K5_02155":
            note = "CAVEAT: Stage 9.4 MIET_mu_ref=0.00000 was presolve=False cycling; Stage 9.10 GLPK presolve=True gives MIET mu*=0.07390, CH4=7.4542 vs DIET mu*=0.11160, CH4=6.6893 -> true mu* crossover ~<=40, NOT <=0!"
        overtake_rows.append({
            "consortium_id": cid, "members": cr["members"],
            "MIET_mu_ref_h1": cr["MIET_mu_ref"], "MIET_CH4_ref": cr["MIET_CH4_ref"],
            "DIET_mu_at_80": cr["DIET_mu_at_80"], "DIET_CH4_at_80": cr["DIET_CH4_at_80"],
            "diet_overtakes_miet_mu_at_cap_e_gDW_h": cr["crossover_cap_mu_e_gDW_h"],
            "diet_overtakes_miet_CH4_at_cap_e_gDW_h": cr["crossover_cap_CH4_e_gDW_h"],
            "caveat_note": note, "evidence_class": "Model-predicted",
        })
    write_tsv(OUT_DIR / "step12_02_diet_overtake_thresholds.tsv", list(overtake_rows[0].keys()), overtake_rows)

    pt_cnt = Counter(r["pair_type"] for r in inter_rows)
    n_le40 = sum(1 for r in overtake_rows if r["diet_overtakes_miet_mu_at_cap_e_gDW_h"] == "<= 40")
    n_le5 = sum(1 for r in overtake_rows if r["diet_overtakes_miet_mu_at_cap_e_gDW_h"] == "<= 5")
    n_le80 = sum(1 for r in overtake_rows if r["diet_overtakes_miet_mu_at_cap_e_gDW_h"] == "<= 80")
    n_never = sum(1 for r in overtake_rows if r["diet_overtakes_miet_CH4_at_cap_e_gDW_h"] == "NEVER_IN_0_80")
    true_aux = [r for r in aux if r["interpretation"] == "LIKELY_TRUE_GENOMIC_AUX"]
    gap_aux = [r for r in aux if r["interpretation"] == "LIKELY_MODEL_ANNOTATION_GAP"]

    lines = [
        "# Stage 12 — Step 12.2: Designed Interactions, Competition Pairs & DIET Overtake Thresholds (v2 Remediated)",
        "",
        "> **Designation:** Preliminary in-silico consortium design, pending experimental calibration.",
        f"> **Generated (UTC):** `{datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}` | **Mode:** Documentation only (no simulation)",
        "",
        "## 1. Complete Within-Consortium Pair Coverage (100% of `C(K,2)` Pairs!)",
        f"- Total `(consortium × pair)` edges documented: **`{len(inter_rows)}/{expected_pairs}`** — " + ", ".join(f"**`{k}`**: `{v}`" for k, v in sorted(pt_cnt.items())) + ".",
        "- **`METH_METH` shared-acetate competition now explicitly documented** (e.g., `mcj` `Ac Ks = 1.2 mM` vs `mma = 3.0 mM` / `mvc = NR` in `01536` & `01532`; `mac = NR` vs `mma = 3.0 mM` in `02154`) plus **`OX_OX` pairs** (`dpr+sfu`, `dpr+gme`, `gme+sfu`). These intra-guild pairs were not run in Stage 8.6 (`OX_METH` focus) and are labeled `Literature-informed hypothesis`.",
        "- **Signature `DIET` donor→acceptor edges (Stage 8.6):** `gme+mcj` (`μ*=0.09364, e⁻=±26.319, CH₄=+1.108`), `gme+mma` (`0.06810, ±30.954, +3.527`), `gme+mba` (`0.06871`, `15.7×` over `MIET`), `gme+mac` (`0.05199, ±22.781, +4.558`).",
        "- **`H₂` competitor pair inside portfolio:** `metz+mth` in `Pool_B_K4_00007` (`MRO = 0.1818`).",
        "",
        "## 2. DIET Capacity at Which DIET Overtakes MIET (`step12_02_diet_overtake_thresholds.tsv`)",
        f"- **For growth rate (`μ*`):** across **`{n_le40}/21`** raw swept Pool A DIET consortia (`02154`, `01536`, `00615`), **`DIET` overtakes `MIET` at `≤ 40 mmol e⁻/gDW/h`**; **`{n_le5}/21`** (`01505`, `gme+mba`) at **`≤ 5`**; **`{n_le80}/21`** (`01956`, `00559`) at **`≤ 80`**; **`1/21`** (`02155`) was listed `<= 0` due to `presolve=False` cycling (corrected in Stage 9.10: `MIET μ*=0.07390` vs `DIET 0.11160`).",
        f"- **For `CH₄` flux at `μ*`:** **`{n_never}/21` show `NEVER_IN_0_80`** (biomass carbon diversion).",
        "- **Note on `01532`, `01147`, `00007`, `00005`, `00038`, `00002`:** absent from `step04_diet_vs_miet_crossover.tsv` because they are `MIET`-only consortia (non-wired `mfi`/`mhu`/`mth`/`metz`).",
        "",
        "## 3. SteadyCom vs. Unforced Dynamic `dFBA` Mode Contrast (Stage 11b)",
        f"- Pure **`DIET` `R01_DIET_02154_batch`**: **`{s11['R01_DIET_02154_batch']['CH4_total_mmol']} mmol CH₄`** (`Ac 5 → 0`, `Prop → {s11['R01_DIET_02154_batch']['S_prop_final_mM']}`, `But 5.0000`, `EtOH 10.0001`); `VFA_NO_AC`: **`{s11['R01_DIET_02154_VFA_NO_AC']['CH4_total_mmol']} mmol CH₄`**.",
        f"- **`MIET` `R05_MIET_01532_batch`**: **`{s11['R05_MIET_01532_batch']['CH4_total_mmol']} mmol CH₄`** (all 4 substrates consumed; `4/5` CSTR persistence vs `2/5` pure `DIET` at `D=0.02 h⁻¹`; lowering `D` to `0.00417 h⁻¹` restores **`5/5`** in `02154`).",
        "",
        "## 4. Thermodynamic Context (`ΔG′` 35 °C / 55 °C) & Auxotrophy Summary",
        "| Pool | Half-reaction | `n_e` | `E′` (V vs SHE) | `ΔG′` @ `−0.30 V` |",
        "|---|---|---:|---|---|",
    ]
    for r in diet_dg:
        lines.append(f"| `{r['pool']}` | `{r['half_rxn_id']}` ({r['role']}) | {r['n_e']} | `{r['E_prime_AD_V_vs_SHE']} V` | `{r['dG_at_E_conduit_minus0.30V_kJ_mol']} kJ/mol` |")
    lines += [
        "",
        "- **`55 °C` van 't Hoff `ΔH°` bias (`vh − eq0.6`):** " + "; ".join(f"`{r['rxn_id']}={r['bias_vh_minus_eq_kJ']}`" for r in vh55) + " kJ/mol.",
        f"- **Auxotrophy KO cross-check (Stage 7.6B):** **`{len(true_aux)}` `LIKELY_TRUE_GENOMIC_AUX`** vs **`{len(gap_aux)}` `LIKELY_MODEL_ANNOTATION_GAP`** (+ `mbg` synthetic-lethal `Gly+Ser`).",
        "",
    ]
    (OUT_DIR / "step12_02_interactions.md").write_text("\n".join(lines), encoding="utf-8")

    audit = [
        "Stage 12 — Step 12.2 Interactions Audit (v2 Remediated)",
        "=======================================================",
        f"Timestamp (UTC): {datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}",
        f"Complete C(K,2) pair coverage: {len(inter_rows)}/{expected_pairs} (100%)",
        f"Pair-type counts: {dict(sorted(pt_cnt.items()))}",
        f"MU crossover counts: <=40:{n_le40}/21, <=5:{n_le5}/21, <=80:{n_le80}/21, 02155_corrected:1/21 | CH4 NEVER_IN_0_80: {n_never}/21",
        f"True genomic auxotrophies cited: {len(true_aux)} (model gaps: {len(gap_aux)})",
        "STATUS: DONE (v2 remediated; documentation only, no simulation)",
    ]
    AUDIT_PATH.write_text("\n".join(audit) + "\n", encoding="utf-8")
    print("\n".join(audit))


if __name__ == "__main__":
    main()
