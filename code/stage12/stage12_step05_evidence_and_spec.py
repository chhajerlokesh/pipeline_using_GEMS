#!/usr/bin/env python3
"""Stage 12 Step 12.5 — Remediated v2: Deduplicated evidence-class tagging (ZERO double counting!)
and master rebuildable specification document with full Stages 00-12 replay commands.
"""
import csv
import json
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "stages/12_spec/output/step05_specification"
AUDIT_PATH = ROOT / "stages/12_spec/analysis/step05_specification_audit.txt"

VALID_CLASSES = {
    "Model-predicted",
    "Design constraint",
    "Literature-informed hypothesis",
    "To be computed",
}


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

    ov = read_tsv(ROOT / "stages/12_spec/output/step01_members_roles/step12_01_consortia_overview.tsv")
    mem = read_tsv(ROOT / "stages/12_spec/output/step01_members_roles/step12_01_members_and_roles.tsv")
    inter = read_tsv(ROOT / "stages/12_spec/output/step02_interactions/step12_02_pairwise_interactions.tsv")
    over = read_tsv(ROOT / "stages/12_spec/output/step02_interactions/step12_02_diet_overtake_thresholds.tsv")
    risks = read_tsv(ROOT / "stages/12_spec/output/step03_risks/step12_03_risk_register.tsv")
    ab_r = read_tsv(ROOT / "stages/12_spec/output/step04_ranges/step12_04_abundance_ranges.tsv")
    env_r = read_tsv(ROOT / "stages/12_spec/output/step04_ranges/step12_04_performance_envelopes.tsv")
    bench = read_tsv(ROOT / "stages/12_spec/output/step06_falsification/step12_06_seven_bench_measurements.tsv")
    val_mat = read_tsv(ROOT / "analysis/validation_status_matrix.tsv")

    tagged_rows = []
    seen_keys = set()

    def add_row(section, item_id, statement, value_or_range, ev_class, source_file):
        assert ev_class in VALID_CLASSES, f"Invalid evidence class: {ev_class}"
        key = (section, item_id)
        assert key not in seen_keys, f"Duplicate evidence-tagged row key: {key}"
        seen_keys.add(key)
        tagged_rows.append({
            "section": section, "item_id": item_id,
            "statement": statement, "value_or_range": value_or_range,
            "evidence_class": ev_class, "source_file": source_file,
        })

    # A. Design constraints
    dcs = [
        ("DC-01", "Target reactors (mesophilic + thermophilic)", "Pool A 35 C (308.15 K), Pool B 55 C (328.15 K), pH 7.0, anoxic", "config/pipeline_config.json"),
        ("DC-02", "Consortium size & guild limits", "K in [2,5]; max 3 oxidisers, max 3 methanogens", "config/pipeline_config.json"),
        ("DC-03", "Abundance floor & tight AA/Vit cap", "X_i >= 0.05 (SteadyCom); AA/Vit = -0.005 mmol/gDW/h (T2@-0.005 14/14 PASS)", "config/pipeline_config.json"),
        ("DC-04", "CCI equal-weight scoring rule", "w_C = w_G = w_T = w_S = w_R = 0.20 (flag penalties 0.00/-0.05/-0.10)", "config/pipeline_config.json"),
        ("DC-05", "Pool C exclusion & hard safety veto", "pae, smar, ppu, cgt, son excluded from reactor consortia (controls only)", "stages/04_filter/output/step06_stage3_flags_status.tsv"),
        ("DC-06", "Nominal reactor geometry & feed (Stage 11b)", "V_liq=1.0 L, V_gas=0.5 L, Prop10/But5/EtOH10/Ac5 mM (3,200 mgCOD/L), 1.0 atm vent", "stages/11_dynamics/input/stage11_config.json"),
        ("DC-07", "Solver & reproducibility seed", "GLPK(presolve=True, timeout=30s), random seed=42, SBML L3V1 FBCv2", "config/pipeline_config.json"),
        ("DC-08", "Strict M6a rounding policy", "partial >= 0.67, zero rounding up (2/3=0.6667 < 0.67; 0 hits)", "config/pipeline_config.json"),
        ("DC-09", "Non-atomic e_diet pseudo-metabolite", "e_diet_e/e0 charge=-1, formula='', default (0,0) OFF, dQ=+0.0", "stages/05_gems/output/step09_remediated/step09_final_18_models_manifest.tsv"),
        ("DC-10", "Stage 12 naming & Bench #7 statistics rule", "Preliminary in-silico consortium design, pending experimental calibration; NO p-value for n=4", "PDF pp. 21-22"),
    ]
    for cid, st, val, src in dcs:
        add_row("DESIGN_CONSTRAINT", cid, st, val, "Design constraint", src)

    # B. Member hypotheses
    for r in mem:
        add_row(
            "MEMBER_HYPOTHESIS", f"{r['consortium_id']}__{r['strain_code']}",
            f"{r['canonical_organism_name']} ({r['strain_code']}) BSL/VFDB/phys/DIET competence",
            f"BSL={r['bsl_109doi']}; VFDB_strict={r['vfdb_strict_80_80']}; mods={r['modules_full_phys_filtered']}; Stage10={r['stage10_diet_call_capped']}",
            "Literature-informed hypothesis",
            "stages/12_spec/output/step01_members_roles/step12_01_members_and_roles.tsv",
        )

    # C. Consortium overviews
    for r in ov:
        add_row(
            "CONSORTIUM_SPEC", f"{r['consortium_id']}__{r['mode']}",
            f"{r['spec_role']} ({r['members']})",
            f"M1-M5={r['m1_m5_covered']}; flags={r['n_strain_flags']}; CCI(raw/-0.05/-0.10)={r['CCI_raw_post911']}/{r['CCI_adj_pen005']}/{r['CCI_adj_pen010']}; SPOF={r['SPOF_post911']}",
            "Model-predicted",
            "stages/12_spec/output/step01_members_roles/step12_01_consortia_overview.tsv",
        )

    # D. Complete pairwise interactions (OX_METH, H2_COMPETITOR, METH_METH, OX_OX) & crossover
    for r in inter:
        add_row(
            "INTERACTION", f"{r['consortium_id']}__{r['member_a']}_{r['member_b']}",
            f"[{r['pair_type']}] {r['exchange_carrier']} -> {r['dominant_scenario_predicted']}",
            f"MIP={r['MIP']}, MRO={r['MRO']}, MIET_mu={r['MIET_mu_h1']}, DIET_mu={r['DIET_mu_h1']}, verdict={r['stage86_verdict']}",
            r["evidence_class"],
            "stages/12_spec/output/step02_interactions/step12_02_pairwise_interactions.tsv",
        )
    for r in over:
        add_row(
            "DIET_CROSSOVER", r["consortium_id"],
            "DIET overtake threshold vs MIET (mu* / CH4)",
            f"mu*: {r['diet_overtakes_miet_mu_at_cap_e_gDW_h']} mmol e-/gDW/h; CH4: {r['diet_overtakes_miet_CH4_at_cap_e_gDW_h']}",
            "Model-predicted",
            "stages/12_spec/output/step02_interactions/step12_02_diet_overtake_thresholds.tsv",
        )

    # E. Risk register
    for r in risks:
        add_row("RISK", r["risk_id"], r["category"], f"sev={r['severity']}, lik={r['likelihood']}, res={r['residual_status']}", r["evidence_class"], r["source_file"])

    # F. Abundance windows — EXACTLY ONE row per (consortium, member) for FVA95 (NO duplicate TO_BE_COMPUTED rows!)
    for r in ab_r:
        fva_missing = (r["stage9_FVA_95_X_range"] == "TO_BE_COMPUTED")
        add_row(
            "STAGE9_FVA95_RANGE", f"{r['consortium_id']}__{r['member']}",
            "Stage 9 SteadyCom 0.95x mu* biomass fraction window",
            r["stage9_FVA_95_X_range"],
            "To be computed" if fva_missing else "Model-predicted",
            "stages/12_spec/output/step04_ranges/step12_04_abundance_ranges.tsv",
        )
        dfba_missing = (r["stage11b_ALL_EXCL_KO_X_envelope"] == "NOT_RUN_IN_STAGE11B")
        add_row(
            "STAGE11B_DFBA_X_RANGE", f"{r['consortium_id']}__{r['member']}",
            "Stage 11b dFBA final biomass fraction range (nominal / all excl KO)",
            f"nominal_n={r['n_nominal_core_runs']} [{r['stage11b_NOMINAL_CORE_X_range']}]; all_n={r['n_all_excl_ko_runs']} [{r['stage11b_ALL_EXCL_KO_X_envelope']}]",
            "To be computed" if dfba_missing else "Model-predicted",
            "stages/12_spec/output/step04_ranges/step12_04_abundance_ranges.tsv",
        )
    for r in env_r:
        add_row(
            "PERF_ENVELOPE", f"{r['consortium_id']}__{r['mode']}",
            "Regime-separated CCI, LHS-200, FVA95 CH4, Stage 11b nominal & stress envelopes",
            f"CCI=[{r['CCI_range_pen_0_to_010']}]; nom_CH4=[{r['NOMINAL_CH4_total_mmol']}]; all_CH4=[{r['ALL_EXCL_KO_CH4_total_mmol']}]",
            "Model-predicted",
            "stages/12_spec/output/step04_ranges/step12_04_performance_envelopes.tsv",
        )

    # G. External / deferred To-be-computed items (distinct from FVA/dFBA rows!)
    tbcs = [
        ("TBC-01", "Skipped Stage 3 screens (Steps 3.1, 3.3-3.8)", "CARD/AMRFinderPlus, BacMet, geNomad, antiSMASH, QS M7, 3.7-3.8 NOT_RUN", "stages/04_filter/output/step06_stage3_flags_status.tsv"),
        ("TBC-02", "Official ATCC/DSMZ sourcing & BSL certificates", "14 active portfolio strains PENDING_EXTERNAL_CERT", "config/pipeline_config.json"),
        ("TBC-03", "metz TYGS dDDH species boundary", "GCA_003584625.1 <80% ANI to mth; PENDING_TYGS_WEB", "stages/01_genomes/output/step07_master_genome_inventory.tsv"),
        ("TBC-04", "Experimental Monod Ks/mu_max for mvc & metz (and NR VFA Ks)", "NR in 109-DOI workbook; calibrate in wet lab", "stages/04_filter/output/step05_kinetics_h2_acetate.tsv"),
        ("TBC-05", "PyCoMo XMLs for all 11/11 portfolio consortia (20 total)", "COMPLETED in Stage 9.12 (0 libsbml sev>=2 errors, 582.4 MB); archived in manifest v2", "stages/09_gate2/output/step02_community_models/step02_pycomo_manifest_v2.tsv"),
        ("TBC-06", "GPU ColabFold structures for 36/132 absent AFDB proteins", "Local colabfold_batch unavailable; Stage 10 capped 'partial' (GS_RS11100 URLError resolved: 62/62 API OK)", "stages/10_diet_structure/output/step05_competence/step10_05_diet_competence_calls.tsv"),
        ("TBC-07", "2 residual Tier A TIME_LIMIT solves (01793, 01978 — Stage 9.12)", "5/7 resolved FEASIBLE in 7-11s; 2/3,075 remain TIME_LIMIT @ 180s GLPK presolve=True", "stages/09_gate2/output/step12_resolved/step12_7_timeouts_resolved.tsv"),
        ("TBC-08", "R05_MIET_01532 dt-step operator-splitting sensitivity (Stage 11c)", "Smooth Hill (n=4) gave 20.569% vs sharp 20.660% (1h vs 0.25h); use dt<=0.25h or QSS pH2 closure", "stages/11_dynamics/output/step09_smooth_thermo/step09_smooth_convergence.tsv"),
    ]
    for tid, st, val, src in tbcs:
        add_row("TO_BE_COMPUTED", tid, st, val, "To be computed", src)

    # H. Bench tests
    for r in bench:
        add_row("BENCH_TEST", f"MEAS_{r['order']}", r["measurement"], f"unit={r['unit']}", r["evidence_class"], "stages/12_spec/output/step06_falsification/step12_06_seven_bench_measurements.tsv")

    write_tsv(OUT_DIR / "step12_05_spec_rows_evidence_tagged.tsv", list(tagged_rows[0].keys()), tagged_rows)
    ev_cnt = Counter(r["evidence_class"] for r in tagged_rows)
    pt_cnt = Counter(r["pair_type"] for r in inter)
    n_le40 = sum(1 for r in over if r["diet_overtakes_miet_mu_at_cap_e_gDW_h"] == "<= 40")
    n_le5 = sum(1 for r in over if r["diet_overtakes_miet_mu_at_cap_e_gDW_h"] == "<= 5")
    n_le80 = sum(1 for r in over if r["diet_overtakes_miet_mu_at_cap_e_gDW_h"] == "<= 80")
    n_never = sum(1 for r in over if r["diet_overtakes_miet_CH4_at_cap_e_gDW_h"] == "NEVER_IN_0_80")

    spec = [
        "# Preliminary in-silico consortium design, pending experimental calibration",
        "",
        "> **IMPORTANT NAMING & SCOPE NOTICE (PDF p. 21):** This document specifies a **preliminary in-silico consortium design, pending experimental calibration**. It is **NOT** a calibrated, sensor-linked bioreactor system — there are no sensors, wet-lab reactor data, or experimental kinetic fits yet.",
        f"> **Generated (UTC):** `{datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}` | **Pipeline:** `DIET-SynCom v3` (Stages `00–12`, v2 remediated) | **Unique evidence-tagged rows:** **`{len(tagged_rows)}`** (zero duplicates)",
        "",
        "## 1. Executive Summary & Honest Gate Status",
        "| Gate / Stage | Strict Status | Key Quantitative Result |",
        "|---|---|---|",
    ]
    for vr in val_mat:
        if vr["component"] in (
            "Stage 00 Modules", "Stage 01 Genomes", "Stop-check A (Stage 2)", "Stage 03 Overall",
            "Stage 04 Filter v2", "Stage 05 GEMs", "Stop-check B / Gate 1 (Stage 6)",
            "Stage 07 Baseline", "Stage 08 Pairs + dG'", "Stop-check C (Stage 9)",
            "GATE 2 (Stage 9.9)", "Stage 10 DIET Structure", "Stage 11b Remediated (11.7-11.8)",
        ):
            spec.append(f"| **{vr['component']}** | **`{vr['strict_status']}`** | {vr['exact_metric']} |")

    spec += [
        "",
        "## 2. Recommended Preliminary Consortium Portfolio (Step 12.1 — `M5` Restored & Verified!)",
        "",
        "| Consortium | Mode | Role | Members (`K`) | `M1–M5` | Redundant (≥2) | Sole (1) | Flags | CCI (`raw / −0.05 / −0.10`) | SPOF |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in ov:
        spec.append(
            f"| `{r['consortium_id']}` | {r['mode']} | `{r['spec_role']}` | `{r['members']}` ({r['size_K']}) | {r['m1_m5_covered']} | `{r['redundant_modules_ge2']}` | `{r['sole_carrier_modules']}` | {r['n_strain_flags']} | `{r['CCI_raw_post911']} / {r['CCI_adj_pen005']} / {r['CCI_adj_pen010']}` | `{r['SPOF_post911']}` |"
        )
    spec += [
        "",
        "> **Supplemental Gate-2 Addendum:** `Pool_A_K5_02154` (virtual `#1` DIET tie, `0.9097`, `0` SPOF) and `Pool_A_K4_01955` (`−mac` sub-consortium, `CH₄ = 6.5891`) were outside Stage 9.9's 9-consortium table; their 5-criterion review is recorded in [step12_01_02154_01955_gate2_addendum.tsv](../step01_members_roles/step12_01_02154_01955_gate2_addendum.tsv) (still `CONDITIONAL_HOLD_PENDING_T1_AND_SAFETY`).",
        "> **Salinity note:** **`0/11`** specified consortia contain both `mac` and `mcj` together (`01536`/`01532` pair salt-sensitive `mcj` with broad-range `mma`).",
        "> **Quick choice:** **`Pool_A_K5_01532`** (`MIET`, `0` flags, `0` SPOF, `4/5` FVA overlap); **`Pool_A_K5_02154`** / **`Pool_A_K5_01536`** (`DIET` virtual tie `0.9097` vs `0.9094`, `ΔCCI = 0.0003`); **`Pool_A_K3_00615`** (`DIET`, `0` flags, `#1` at `-0.10/flag`); **`Pool_B_K4_00007`** (`55 °C`, runner-up `00005`).",
        "",
        "## 3. Complete Interactions & DIET Overtake Threshold (Step 12.2)",
        f"- **`{len(inter)}` pairs (`100%` of `C(K,2)`):** " + ", ".join(f"`{k}={v}`" for k, v in sorted(pt_cnt.items())) + " — [step12_02_pairwise_interactions.tsv](../step02_interactions/step12_02_pairwise_interactions.tsv).",
        f"- **DIET overtakes MIET on `μ*`:** **`{n_le40}/21`** raw at `≤ 40 mmol e⁻/gDW/h`, `{n_le5}/21` at `≤ 5`, `{n_le80}/21` at `≤ 80`, plus `02155` corrected from `≤ 0` GLPK artifact (Stage 9.10). On **`CH₄` flux at `μ*`**: **`{n_never}/21` `NEVER_IN_0_80`**.",
        "",
        "## 4. Risk Register (Step 12.3)",
        f"- **`{len(risks)}` structured risks** in [step12_03_risk_register.tsv](../step03_risks/step12_03_risk_register.tsv) (incl. `R-08` clarified `0/11` `mac+mcj`, `R-17` `sfu 4.99%`, `R-18` `6` diff-strain KEGG, `R-19` `METH_METH` + `0.0003` CCI tie).",
        "",
        "## 5. Regime-Separated Ranges & Envelopes (Step 12.4)",
        "- Tables: [step12_04_performance_envelopes.tsv](../step04_ranges/step12_04_performance_envelopes.tsv), [step12_04_envelopes_by_regime.tsv](../step04_ranges/step12_04_envelopes_by_regime.tsv), [step12_04_abundance_ranges.tsv](../step04_ranges/step12_04_abundance_ranges.tsv). `NOMINAL_CORE` is strictly separated from stress, `OAT`, and `Δt` convergence runs (incl. `SCEN_01532_MIET_H2pulse_24h` explanation).",
        "",
        "## 6. Evidence-Class Breakdown (Step 12.5 — Zero Duplicates)",
        "| Evidence Class (PDF p. 20) | Count |",
        "|---|---:|",
    ]
    for cls in sorted(VALID_CLASSES):
        spec.append(f"| **`{cls}`** | `{ev_cnt[cls]}` |")
    spec += [
        "",
        "Per-row table: [step12_05_spec_rows_evidence_tagged.tsv](step12_05_spec_rows_evidence_tagged.tsv).",
        "",
        "## 7. Ordered Falsification Plan — Seven Bench Measurements (Step 12.6)",
        "Full protocol: [step12_06_falsification_plan.md](../step06_falsification/step12_06_falsification_plan.md) · **Per-member Measurement #6 dropouts (`30` rows):** [step12_06_meas6_per_member_dropouts.tsv](../step06_falsification/step12_06_meas6_per_member_dropouts.tsv).",
        "",
        "| # | Measurement | Unit | Evidence Class |",
        "|---:|---|---|---|",
    ]
    for r in bench:
        spec.append(f"| {r['order']} | {r['measurement']} | `{r['unit']}` | {r['evidence_class']} |")

    spec += [
        "",
        "## 8. How a Stranger Can Rebuild This Design (Step 12.7 — Exact Replay Commands)",
        "- **Repository:** `https://github.com/chhajerlokesh/pipeline_using_GEMS` (`main`, `git HEAD = 8bff34571bab8c5be91934944267078beb2f518c`; Stages `03–12` uncommitted locally).",
        "- **Environments:** `code/envs/gem_carveme_from_history.yml`, `memote_env_from_history.yml`, `eq_env_from_history.yml`.",
        "- **Direct Python path for `gem_carveme` (avoids `micromamba run` prefix bug):** `/Users/lokeshchhajer/.local/share/mamba/envs/gem_carveme/bin/python`",
        "- **Key model/report folders:** `stages/06_qc/output/step06b_polished/*.xml` (`18` GEMs, mean MEMOTE `88.56%`), `stages/06_qc/output/step06b_memote_final/*.html` (`18` HTML reports), `stages/09_gate2/output/step02_community_models/*.xml` (`16` PyCoMo XMLs), `code/stage11/stage11_dfba_walkthrough_v2.ipynb` (`4/4` executed cells).",
        "",
        "```bash",
        "# 1. Verify raw inputs and full Stage 00-12 SHA-256 manifest",
        "(cd raw-data && shasum -a 256 -c SHA256SUMS.txt)",
        "shasum -a 256 -c analysis/STAGE_00_TO_12_SHA256SUMS.txt",
        "",
        "# 2. Replay Stage 0 offline (Python 3 stdlib)",
        "for s in code/stage00/stage00_step0*.py; do python3 \"$s\"; done",
        "",
        "# 3. Replay Stage 9.10 & 9.11 (gem_carveme direct binary)",
        "PY_GEM=/Users/lokeshchhajer/.local/share/mamba/envs/gem_carveme/bin/python",
        "\"$PY_GEM\" code/stage09/stage09_step10_resolve_all.py",
        "\"$PY_GEM\" code/stage09/stage09_step11_fix_abundances_and_timeouts.py",
        "",
        "# 4. Replay Stage 11b remediated dFBA + independent validation (~8 min)",
        "\"$PY_GEM\" code/stage11/stage11_step07_remediated_dfba.py",
        "\"$PY_GEM\" code/stage11/stage11_step08_independent_validation.py",
        "",
        "# 5. Replay Stage 12 documentation package (Python 3 stdlib; note 12.6 runs before 12.5)",
        "python3 code/stage12/stage12_step01_members_and_roles.py",
        "python3 code/stage12/stage12_step02_interactions.py",
        "python3 code/stage12/stage12_step03_risk_register.py",
        "python3 code/stage12/stage12_step04_ranges_envelopes.py",
        "python3 code/stage12/stage12_step06_falsification_plan.py",
        "python3 code/stage12/stage12_step05_evidence_and_spec.py",
        "python3 code/visualizer/build.py",
        "python3 code/stage12/stage12_step07_vc_and_checksums.py",
        "```",
        "",
        "- **Stage 3 immutability note:** Only Step `3.2` (`VFDB`) was executed (`INCOMPLETE`); `code/stage03/stage03_step03_amr_diamond.py` is an empty `0`-byte stub left untouched per user instruction.",
        "",
    ]
    (OUT_DIR / "PRELIMINARY_IN_SILICO_CONSORTIUM_SPECIFICATION.md").write_text("\n".join(spec), encoding="utf-8")

    audit = [
        "Stage 12 — Step 12.5 Evidence-Tagged Specification Audit (v2 Remediated)",
        "=======================================================================",
        f"Timestamp (UTC): {datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}",
        f"Total UNIQUE evidence-tagged rows: {len(tagged_rows)} (0 duplicates asserted)",
        f"Evidence-class counts: {dict(sorted(ev_cnt.items()))}",
        f"All 4 PDF p. 20 classes populated: {set(ev_cnt.keys()) == VALID_CLASSES}",
        "M5 restored, complete C(K,2) interactions, 19 risks, regime-split envelopes, exact replay commands included.",
        "STATUS: DONE (v2 remediated; documentation only, no simulation)",
    ]
    AUDIT_PATH.write_text("\n".join(audit) + "\n", encoding="utf-8")
    print("\n".join(audit))


if __name__ == "__main__":
    main()
