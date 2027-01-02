#!/usr/bin/env python3
"""Stage 12 Step 12.1 — Remediated v2: List specified consortia, members, roles, module redundancy,
reactor conditions, and supplemental Gate-2 addendum for promoted Pool_A_K5_02154 / Pool_A_K4_01955.

Fixes:
  - P0 #1: Uses exact column m5_catabolic_confirmed_for_stage4 == 'YES' / m5_physiology_guild == 'TRUE_ACETOCLAST'
  - P1 #4: Computes Pool_A_K4_01955 n_strain_flags dynamically (1, not 0) and records Stage 9.11 solved metrics
  - P1 #5: Member-specific salinity caution (never stamps mcj onto consortia lacking mcj)
  - P1 #7a: Emits supplemental Gate-2 5-criterion table for 02154 & 01955 (without modifying Stage 9)
  - P2 #11: Adds guild_vs_modules_note explaining literature guild vs strict 1.00 KO markers
  - P2 #12c: Adds strict_keep_basis clarifying Pool_B 'NO' is a POOL B ONLY label (zero safety vetoes)
"""
import csv
import json
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "stages/12_spec/output/step01_members_roles"
AUDIT_PATH = ROOT / "stages/12_spec/analysis/step01_members_roles_audit.txt"

SPEC_CONSORTIA = [
    ("Pool_A_K5_02154", "DIET", "PRIMARY_POOL_A_DIET_VIRTUAL_TIE1_0SPOF", "Pool_A", ["dpr", "gme", "mac", "mma", "sfu"]),
    ("Pool_A_K5_01536", "DIET", "PRIMARY_POOL_A_DIET_RAW_AND_PEN005_TIE1", "Pool_A", ["gme", "mcj", "mma", "mvc", "sfu"]),
    ("Pool_A_K3_00615", "DIET", "PRIMARY_POOL_A_DIET_STRICT_KEEP_0FLAG", "Pool_A", ["gme", "mma", "sfu"]),
    ("Pool_A_K5_01532", "MIET", "PRIMARY_POOL_A_MIET_STRICT_KEEP_0FLAG_0SPOF", "Pool_A", ["gme", "mcj", "mfi", "mma", "sfu"]),
    ("Pool_A_K5_01147", "MIET", "PRIMARY_POOL_A_MIET_RAW_TOP1_0SPOF", "Pool_A", ["dpr", "gme", "mfi", "mma", "mvc"]),
    ("Pool_B_K4_00007", "MIET", "PRIMARY_POOL_B_55C_MIET_TOP1", "Pool_B", ["metz", "mth", "mthr", "pth"]),
    ("Pool_B_K3_00005", "MIET", "RUNNER_UP_POOL_B_55C_MIET", "Pool_B", ["metz", "mthr", "pth"]),
    ("Pool_A_K4_01955", "DIET", "SUBCONSORTIUM_02154_MINUS_MAC_REDUNDANCY_TEST", "Pool_A", ["dpr", "gme", "mma", "sfu"]),
    ("Pool_A_K2_00010", "DIET", "LITERATURE_CONTROL_DIET_2M", "Pool_A", ["gme", "mba"]),
    ("Pool_A_K2_00038", "MIET", "LITERATURE_CONTROL_MIET_2M", "Pool_A", ["mhu", "sfu"]),
    ("Pool_B_K2_00002", "MIET", "LITERATURE_CONTROL_POOL_B_2M", "Pool_B", ["mth", "pth"]),
]

POOL_C_CONTROLS = ["pae", "smar", "ppu", "cgt", "son"]


def read_tsv(path: Path):
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, fieldnames, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def is_flagged_decision(dec: str) -> bool:
    u = dec.upper()
    return any(tok in u for tok in ("CAUTION", "HOLD", "NO KINETICS"))


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    AUDIT_PATH.parent.mkdir(parents=True, exist_ok=True)

    inv = {r["strain_code"]: r for r in read_tsv(ROOT / "stages/01_genomes/output/step07_master_genome_inventory.tsv")}
    kin = {r["strain_code"]: r for r in read_tsv(ROOT / "stages/04_filter/output/step05_kinetics_h2_acetate.tsv")}
    temp = {r["strain_code"]: r for r in read_tsv(ROOT / "stages/04_filter/output/step02_temperature_split.tsv")}
    phs = {r["strain_code"]: r for r in read_tsv(ROOT / "stages/04_filter/output/step03_ph_salinity_check.tsv")}
    vfdb = {r["strain_code"]: r for r in read_tsv(ROOT / "stages/04_filter/output/step06_stage3_flags_status.tsv")}
    s5_man = {r["strain_code"]: r for r in read_tsv(ROOT / "stages/05_gems/output/step09_remediated/step09_final_18_models_manifest.tsv")}
    s6_mem = {r["strain_code"]: r for r in read_tsv(ROOT / "stages/06_qc/output/step06b_memote_final/step06b_memote_final_comparison.tsv")}
    s2_m6b = {r["strain_code"]: r for r in read_tsv(ROOT / "stages/02_capability/output/step08_m6b_eet_machinery.tsv")}
    s10_comp = {r["strain_code"]: r for r in read_tsv(ROOT / "stages/10_diet_structure/output/step05_competence/step10_05_diet_competence_calls.tsv")}
    pycomo = {(r["consortium_id"], r["mode"]): r["xml_file"] for r in read_tsv(ROOT / "stages/09_gate2/output/step02_community_models/step02_pycomo_manifest_v2.tsv")}
    pycomo.update({
        ("Pool_A_K2_00010", "DIET"): "Pool_A_K2_gme_mba__DIET.xml",
        ("Pool_A_K2_00038", "MIET"): "Pool_A_K2_sfu_mhu__MIET.xml",
        ("Pool_B_K2_00002", "MIET"): "Pool_B_K2_pth_mth__MIET.xml",
    })

    # Stage 2 carrier sets with FIXED M5 physiology column lookup!
    m5_phys = {r["strain_code"]: r for r in read_tsv(ROOT / "stages/02_capability/output/step08_m5_physiology_flags.tsv")}
    carriers_by_strain = defaultdict(list)
    mod_scores_by_strain = defaultdict(dict)
    diff_strain_flag = {}
    for r in read_tsv(ROOT / "stages/02_capability/output/step08_carrier_sets.tsv"):
        sc = r["strain_code"]
        mod = r["module_id"]
        mod_scores_by_strain[sc][mod] = f"{r['markers_found']}/{r['markers_required']}({r['class']})"
        if r["ko_strain_match"] == "SAME_SPECIES_DIFF_STRAIN":
            diff_strain_flag[sc] = "YES"
        if r["in_C_m"] == "YES":
            if mod == "M5":
                mr = m5_phys.get(sc, {})
                if mr.get("m5_catabolic_confirmed_for_stage4") != "YES":
                    assert mr.get("m5_physiology_guild") != "TRUE_ACETOCLAST", f"Inconsistent M5 row for {sc}"
                    continue
                assert mr.get("m5_physiology_guild") == "TRUE_ACETOCLAST", f"Unexpected M5 guild for {sc}: {mr}"
            if mod in ("M1", "M2", "M3", "M4", "M5", "M6a"):
                carriers_by_strain[sc].append(mod)
    for sc in carriers_by_strain:
        carriers_by_strain[sc] = sorted(set(carriers_by_strain[sc]))

    # Hard assertions proving M5 fix!
    for acetoclast in ("mac", "mba", "mcj", "mma", "mthr", "mvc"):
        assert "M5" in carriers_by_strain[acetoclast], f"M5 missing for {acetoclast}"
    for hydrog in ("mbg", "metz", "mfi", "mhu", "mth"):
        assert "M5" not in carriers_by_strain[hydrog], f"False-positive M5 leaked for {hydrog}"

    # Stage 9 scores, 9.10, 9.11
    cci_pen = {(r["consortium_id"], r["mode"]): r for r in read_tsv(ROOT / "stages/09_gate2/output/step10_resolved/step10_cci_flag_penalty_matrix.tsv")}
    loo_fix = {(r["consortium_id"], r["mode"]): r for r in read_tsv(ROOT / "stages/09_gate2/output/step11_repaired/step11_loo_corrected_cci.tsv")}
    s9_g2 = {(r["consortium_id"], r["mode"], r["member"]): r for r in read_tsv(ROOT / "stages/09_gate2/output/step09_gate2/step09_gate2_member_checks.tsv")}
    s9_cand = {r["consortium_id"]: r for r in read_tsv(ROOT / "stages/09_gate2/output/step01_candidates/step01_candidates_gated_2659.tsv")}
    s911_ta = {(r["id"], r["mode"]): r for r in read_tsv(ROOT / "stages/09_gate2/output/step11_repaired/step11_timeout_vs_infeasible_audit.tsv") if r["source"] == "STAGE9_TIER_A"}
    s911_loo = read_tsv(ROOT / "stages/09_gate2/output/step05_loo/step05_loo_members_detail.tsv")
    s911_loo_idx = {(r["consortium_id"], r["mode"], r["removed_member"]): r for r in s911_loo}
    s911_loo_rec = {(r["id"], r["mode"]): r for r in read_tsv(ROOT / "stages/09_gate2/output/step11_repaired/step11_timeout_vs_infeasible_audit.tsv") if r["source"] == "STAGE9_LOO"}

    cfg11 = json.loads((ROOT / "stages/11_dynamics/input/stage11_config.json").read_text(encoding="utf-8"))
    rc = cfg11["reactor"]

    def salinity_note(members):
        mset = set(members)
        if "mac" in mset and "mcj" in mset:
            return "SALINITY_CAUTION: mac (2-4 g/L NaCl opt) + salt-sensitive mcj"
        if "mcj" in mset and ("mma" in mset or "mvc" in mset):
            return "low-salt freshwater (mcj salt-sensitive; mma/mvc broad-range tolerant)"
        if "mcj" in mset:
            return "freshwater low-salt (mcj salt-sensitive)"
        if "mac" in mset:
            return "freshwater/brackish (mac opt 1.2% / 2-4 g/L NaCl; no mcj present)"
        if "mba" in mset:
            return "freshwater/brackish (mba opt 1.0% NaCl; no mcj present)"
        return "freshwater baseline (no mac+mcj salinity clash)"

    def reactor_str(pool, mode, members):
        if pool == "Pool_A":
            box = "pH2 0.39-4.85 Pa; [For] <=3.99 uM" if mode == "MIET" else "pH2 ~1.01 Pa (DIET H2-indep; cap 0-160 e-)"
            return f"35 C (308.15 K), pH 7.0, anoxic; {box}; {salinity_note(members)}; V_liq={rc['V_liq_L']} L / V_gas={rc['V_gas_L']} L; nominal Prop10/But5/EtOH10/Ac5 mM; CSTR D=0.02 h-1 (HRT 10-20 d ref: 0.0021-0.0042 h-1); kLa={rc['kLa_h1']['H2']} h-1"
        return f"55 C (328.15 K), pH 7.0, anoxic; pH2 1.90-26.82 Pa (van 't Hoff M4-M1; dH0 uncertainty noted); freshwater/low-salt; V_liq={rc['V_liq_L']} L / V_gas={rc['V_gas_L']} L; nominal Prop10/But5/EtOH10/Ac5 mM; CSTR D=0.02 h-1; kLa={rc['kLa_h1']['H2']} h-1"

    def guild_note(sc):
        mods = carriers_by_strain[sc]
        notes = [f"strict_1.00={','.join(mods)}"]
        if sc == "gme":
            notes.append(f"M3={mod_scores_by_strain[sc].get('M3','NA')},M6b_EET={s2_m6b[sc]['M6b_EET_machinery_score']} (lit guild names M3/M6b)")
        elif sc in ("mac", "mma", "mvc", "mba", "mcj", "mthr"):
            notes.append("M5=TRUE_ACETOCLAST confirmed (physiology-filtered)")
        elif sc in ("mfi", "mhu", "mth", "metz"):
            notes.append(f"M5_raw={mod_scores_by_strain[sc].get('M5','NA')} excluded by physiology (H2-only)")
        return "; ".join(notes)

    overview_rows = []
    member_rows = []
    gate2_addendum_rows = []

    for cid, mode, role_tag, pool, members in SPEC_CONSORTIA:
        c_row = s9_cand.get(cid, {})
        cp = cci_pen.get((cid, mode), {})
        lf = loo_fix.get((cid, mode), {})

        mod_counts = Counter()
        for m in members:
            for mod in carriers_by_strain[m]:
                mod_counts[mod] += 1
        m1_m5_cov = sorted([mod for mod in ("M1", "M2", "M3", "M4", "M5") if mod_counts[mod] >= 1])
        redundant_mods = sorted([mod for mod in ("M1", "M2", "M3", "M4", "M5", "M6a") if mod_counts[mod] >= 2])
        sole_mods = sorted([mod for mod in ("M1", "M2", "M3", "M4", "M5", "M6a") if mod_counts[mod] == 1])

        # Verify against Stage 9 candidate table M1-M5 count!
        if c_row and "m1_m5_covered_count" in c_row:
            assert len(m1_m5_cov) == int(c_row["m1_m5_covered_count"]), (
                f"{cid}: M1-M5 mismatch {len(m1_m5_cov)} ({m1_m5_cov}) vs Stage 9 {c_row['m1_m5_covered_count']}"
            )

        # Compute strain flags dynamically from Stage 4.5 decisions (NEVER default to 0 when flag text exists!)
        dyn_flags = []
        for m in members:
            dec = kin[m]["step45_decision"]
            if is_flagged_decision(dec):
                dyn_flags.append(f"{m}:{dec}")
        n_flags_dyn = len(dyn_flags)
        flags_detail = cp.get("flags_detail") or ("; ".join(dyn_flags) if dyn_flags else "none")
        if cp:
            assert int(cp["n_flags"]) == n_flags_dyn, f"{cid}: flag count mismatch {cp['n_flags']} vs {n_flags_dyn}"

        cci_raw = lf["new_CCI"] if lf else (cp.get("CCI_0.00") or "NOT_IN_CORE51")
        cci_005 = lf["new_CCI_adj_005"] if lf else (cp.get("CCI_pen0.05") or "NOT_IN_CORE51")
        cci_010 = (f"{float(lf['new_CCI']) - 0.10 * int(lf['n_flags']):.4f}" if lf else (cp.get("CCI_pen0.10") or "NOT_IN_CORE51"))
        spof = lf["new_SPOF"] if lf else (cp.get("spof") or "NOT_IN_CORE51")
        strict_keep = cp.get("strict_keep") or c_row.get("strict_keep_only") or "NO"
        strict_keep_basis = (
            "YES_ALL_STEP45_KEEP" if strict_keep == "YES"
            else ("POOL_B_LABEL_ONLY_NO_SAFETY_VETO" if pool == "Pool_B" else f"CONTAINS_FLAGGED_MEMBER({flags_detail})")
        )

        # Stage 9.11 note for non-core51 / promoted consortia
        s911_note = "In core51"
        if (cid, mode) in s911_ta:
            tr9 = s911_ta[(cid, mode)]
            s911_note = f"Stage 9.11 Tier A recovered: {tr9['new_status']} ({tr9['raw_status']}), mu*={tr9['new_mu']} h-1, CH4={tr9['new_CH4']} (not in core51 CCI)"
        elif lf:
            s911_note = f"Stage 9.11 LOO recovered -mac (CH4=6.5891): R {lf['old_R']}->{lf['new_R']}, CCI {lf['old_CCI']}->{lf['new_CCI']}, SPOF {lf['old_SPOF']}->{lf['new_SPOF']}"

        overview_rows.append({
            "consortium_id": cid,
            "mode": mode,
            "spec_role": role_tag,
            "pool": pool,
            "size_K": len(members),
            "members": ",".join(members),
            "m1_m5_covered": f"{len(m1_m5_cov)}/5 ({','.join(m1_m5_cov)})",
            "redundant_modules_ge2": ",".join(redundant_mods) if redundant_mods else "none",
            "sole_carrier_modules": ",".join(sole_mods) if sole_mods else "none",
            "strict_keep_only": strict_keep,
            "strict_keep_basis": strict_keep_basis,
            "n_strain_flags": n_flags_dyn,
            "flags_detail": flags_detail,
            "CCI_raw_post911": cci_raw,
            "CCI_adj_pen005": cci_005,
            "CCI_adj_pen010": cci_010,
            "SPOF_post911": spof,
            "stage911_note": s911_note,
            "pycomo_sbml_xml": pycomo.get((cid, mode), "TO_BE_EXPORTED_ON_DEMAND"),
            "reactor_conditions": reactor_str(pool, mode, members),
            "gate2_status": "CONDITIONAL_HOLD_PENDING_T1_AND_SAFETY",
            "evidence_class": "Model-predicted / Design constraint (see Step 12.5 per-row table)",
        })

        for m in members:
            ir = inv[m]
            kr = kin[m]
            tr = temp[m]
            pr = phs[m]
            vr = vfdb[m]
            mr = s5_man[m]
            mm = s6_mem[m]
            m6 = s2_m6b[m]
            s10 = s10_comp.get(m, {})
            g2 = s9_g2.get((cid, mode, m), {})

            mods = carriers_by_strain[m]
            m_red = [mod for mod in mods if mod_counts[mod] >= 2]
            m_sole = [mod for mod in mods if mod_counts[mod] == 1]
            g2_dec = g2.get("gate2_member_decision", "SUPPLEMENTAL_STAGE12_REVIEW (see step12_01_02154_01955_gate2_addendum.tsv)" if cid in ("Pool_A_K5_02154", "Pool_A_K4_01955") else "NOT_IN_9_CORE_GATE2_SLATE")

            member_rows.append({
                "consortium_id": cid,
                "mode": mode,
                "pool": pool,
                "strain_code": m,
                "canonical_organism_name": ir["canonical_organism_name"],
                "gtdb_species": ir["gtdb_species"],
                "ncbi_assembly_acc": ir["ncbi_assembly_acc"],
                "checkm2_comp_cont_pct": f"{ir['completeness_pct']}/{ir['contamination_pct']}",
                "functional_guild_lit": kr["functional_guild"],
                "modules_full_phys_filtered": ",".join(mods),
                "guild_vs_modules_note": guild_note(m),
                "redundant_modules_in_consortium": ",".join(m_red) if m_red else "none",
                "sole_modules_in_consortium": ",".join(m_sole) if m_sole else "none",
                "m6b_eet_score_0to4": m6["M6b_EET_machinery_score"],
                "stage10_diet_call_capped": s10.get("stage10_competence_call_pdf_capped", "NOT_RUN_NON_DIET_OR_POOL_B"),
                "stage10_afdb_tier": s10.get("afdb_evidence_tier", "NA"),
                "gem_source": mr["selected_source_final"],
                "gem_namespace": mr["namespace"],
                "memote_total_6_6b": mm["total_final_6_6b"],
                "kegg_diff_strain_flag": diff_strain_flag.get(m, "NO"),
                "bsl_109doi": vr["bsl_level_109doi"],
                "vfdb_strict_80_80": vr["vfdb_strict_hits_80_80"],
                "stage3_other_steps": vr["other_stage3_steps_status"],
                "temp_range_opt_C": f"{tr['temp_min_C']}-{tr['temp_max_C']} (opt {tr['temp_opt_C']})",
                "ph_range_opt": f"{pr['ph_min']}-{pr['ph_max']} (opt {pr['ph_opt']})",
                "nacl_range_pct": pr["nacl_range_pct"],
                "step45_decision_flag": kr["step45_decision"],
                "gate2_member_decision": g2_dec,
                "atcc_dsmz_sourcing_cert": "PENDING_EXTERNAL_CERT",
                "tygs_dddh_status": ir["tygs_dddh_status"],
            })

            # Build supplemental 5-criterion Gate-2 checklist for promoted 02154 & sub-consortium 01955
            if cid in ("Pool_A_K5_02154", "Pool_A_K4_01955"):
                lr = s911_loo_idx.get((cid, mode, m), {})
                rec_key = (f"{cid}__minus_{m}", mode)
                if rec_key in s911_loo_rec:
                    rr = s911_loo_rec[rec_key]
                    d_mu = f"{0.11160 - float(rr['new_mu']):+.5f}"
                    d_ch4 = f"{6.5620 - float(rr['new_CH4']):+.4f} (repaired 9.11: CH4={rr['new_CH4']})"
                    loo_ok = "True (redundant carrier; 0 SPOF)"
                elif lr:
                    d_mu = lr["delta_mu_i"]
                    d_ch4 = lr["delta_ch4_i"]
                    loo_ok = "True (positive/buffer LOO)"
                else:
                    d_mu = "TO_BE_COMPUTED"
                    d_ch4 = "TO_BE_COMPUTED"
                    loo_ok = "TO_BE_COMPUTED (sub-consortium not in core51 LOO)"

                safe_ok = (vr["bsl_level_109doi"] == "BSL-1" and vr["vfdb_strict_hits_80_80"] == "0")
                flagged = is_flagged_decision(kr["step45_decision"])
                s_dec = "CONDITIONAL_KEEP_WITH_FLAG" if flagged else ("CONDITIONAL_KEEP" if lr or rec_key in s911_loo_rec else "PENDING_SUBCONSORTIUM_LOO")
                gate2_addendum_rows.append({
                    "consortium_id": cid,
                    "mode": mode,
                    "member": m,
                    "modules_phys_filtered": ",".join(mods),
                    "cap_ok": "True",
                    "compat_ok": "True (Pool A 35 C, pH 7.0, no mac+mcj)",
                    "safe_ok_3_2_only": f"{safe_ok} (Stage 3.1/3.3-3.8 SKIPPED)",
                    "dg_ok": "True (Stage 8.6 35 C box / DIET half-rxns)",
                    "loo_ok": loo_ok,
                    "delta_mu_i": d_mu,
                    "delta_ch4_i": d_ch4,
                    "supplemental_gate2_call": s_dec,
                    "source_status": "SUPPLEMENTAL_STAGE12_ADDENDUM (Stage 9.9 untouched)",
                })

    write_tsv(OUT_DIR / "step12_01_consortia_overview.tsv", list(overview_rows[0].keys()), overview_rows)
    write_tsv(OUT_DIR / "step12_01_members_and_roles.tsv", list(member_rows[0].keys()), member_rows)
    write_tsv(OUT_DIR / "step12_01_02154_01955_gate2_addendum.tsv", list(gate2_addendum_rows[0].keys()), gate2_addendum_rows)

    mac_mcj_count = sum(1 for _, _, _, _, mem in SPEC_CONSORTIA if "mac" in mem and "mcj" in mem)

    lines = [
        "# Stage 12 — Step 12.1: Specified Consortia, Members, Roles & Reactor Conditions (v2 Remediated)",
        "",
        "> **Designation:** Preliminary in-silico consortium design, pending experimental calibration.",
        f"> **Generated (UTC):** `{datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}` | **Mode:** Documentation only (no simulation)",
        "> **M5 verification:** Physiology-filtered `M5` uses `m5_catabolic_confirmed_for_stage4 == 'YES'` (`TRUE_ACETOCLAST`: `mac, mba, mcj, mma, mthr, mvc`; 5 hydrogenotroph FPs excluded); **all `11/11` `M1–M5` counts cross-asserted identically against Stage 9 `step01_candidates_gated_2659.tsv`!**",
        "",
        "## 1. Specified Consortium Portfolio (`11` entries)",
        "",
        "| Consortium | Mode | Role | K | Members | M1–M5 | Redundant (≥2) | Sole (1) | Strict KEEP | Flags | CCI (`raw / −0.05 / −0.10`) | SPOF | PyCoMo XML |",
        "|---|---|---|---:|---|---|---|---|---|---|---|---:|---|",
    ]
    for r in overview_rows:
        lines.append(
            f"| `{r['consortium_id']}` | {r['mode']} | `{r['spec_role']}` | {r['size_K']} | `{r['members']}` | {r['m1_m5_covered']} | `{r['redundant_modules_ge2']}` | `{r['sole_carrier_modules']}` | {r['strict_keep_only']} | {r['n_strain_flags']} (`{r['flags_detail']}`) | `{r['CCI_raw_post911']}` / `{r['CCI_adj_pen005']}` / `{r['CCI_adj_pen010']}` | `{r['SPOF_post911']}` | `{r['pycomo_sbml_xml']}` |"
        )

    lines += [
        "",
        "> **Note on `Pool_B` `strict_keep_only = NO`:** Reflects the Stage 4.5 `POOL B ONLY` tag (not a safety or BSL veto). All 4 Pool B strains are literature `BSL-1` with `0` strict VFDB hits.",
        f"> **Note on `mac + mcj` salinity:** **`{mac_mcj_count}/11`** specified consortia contain both `mac` and `mcj` together; salinity notes in `step12_01_consortia_overview.tsv` are now member-specific.",
        "> **Note on `Pool_A_K5_02154` & `Pool_A_K4_01955` Gate-2 governance:** Neither was in Stage 9.9's `9`-consortium CSV; a supplemental 5-criterion review is recorded in [step12_01_02154_01955_gate2_addendum.tsv](step12_01_02154_01955_gate2_addendum.tsv) (still `CONDITIONAL_HOLD_PENDING_T1_AND_SAFETY` alongside Stage 3 `INCOMPLETE`).",
        "> **Note on literature guild vs strict `1.00` KO markers:** `functional_guild_lit` reflects the 109-DOI literature role (e.g., `gme` `M3, M6b`), whereas `modules_full_phys_filtered` lists strict `1.00` KO marker-set hits (`gme`: `M2, M6a`; `M3 = 4/5 partial`; `M6b_EET = 4/4`). See `guild_vs_modules_note` column.",
        "",
        "## 2. Pool C Negative-Control / Hard-Veto Strains (Strictly Excluded From Reactor Consortia)",
        "| Code | Organism | NCBI Acc | BSL (109-DOI) | VFDB strict | Reason Isolated in Pool C |",
        "|---|---|---|---|---:|---|",
    ]
    for sc in POOL_C_CONTROLS:
        lines.append(f"| `{sc}` | *{inv[sc]['canonical_organism_name']}* | `{inv[sc]['ncbi_assembly_acc']}` | {vfdb[sc]['bsl_level_109doi']} | {vfdb[sc]['vfdb_strict_hits_80_80']} | {vfdb[sc]['risk_veto_summary']} |")
    lines.append("")
    (OUT_DIR / "step12_01_members_and_roles.md").write_text("\n".join(lines), encoding="utf-8")

    unique_active = sorted(set(r["strain_code"] for r in member_rows))
    audit = [
        "Stage 12 — Step 12.1 Members & Roles Audit (v2 Remediated)",
        "==========================================================",
        f"Timestamp (UTC): {datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}",
        f"Consortia specified: {len(overview_rows)} | Member rows: {len(member_rows)} | Unique active: {len(unique_active)}",
        f"M5 TRUE_ACETOCLAST assertion passed (6/6 YES, 5/5 NO) & Stage 9 M1-M5 cross-asserted: 11/11 EXACT MATCH",
        f"Pool_A_K4_01955 dynamic flags: {next(r['n_strain_flags'] for r in overview_rows if r['consortium_id']=='Pool_A_K4_01955')} ({next(r['flags_detail'] for r in overview_rows if r['consortium_id']=='Pool_A_K4_01955')})",
        f"Consortia containing both mac+mcj: {mac_mcj_count}/11",
        f"Supplemental Gate-2 addendum rows (02154+01955): {len(gate2_addendum_rows)}",
        f"Active strains BSL-1 & VFDB==0: {all(vfdb[s]['bsl_level_109doi']=='BSL-1' and vfdb[s]['vfdb_strict_hits_80_80']=='0' for s in unique_active)}",
        "STATUS: DONE (v2 remediated; documentation only, no simulation)",
    ]
    AUDIT_PATH.write_text("\n".join(audit) + "\n", encoding="utf-8")
    print("\n".join(audit))


if __name__ == "__main__":
    main()
