#!/usr/bin/env python3
"""Stage 12 Step 12.7 — Remediated v2: VC hygiene, Stage 3 immutability, wording guard,
and COMPLETE Stage 00-12 SHA-256 manifest covering ALL scripts (00-12), conda envs, raw-data
manifests, 18 single-strain SBMLs, 18 MEMOTE HTML reports, 16 PyCoMo community SBMLs,
29 Stage 11b CSVs, README/pipeline.html/trackers, and all Stage 12 deliverables.

NEVER runs git commit or git push. Excludes 0-byte Stage 3 stub and self-referential
step12_07_deliverables_inventory.tsv from hashing (both noted transparently).
"""
import csv
import hashlib
import json
import re
import subprocess
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "stages/12_spec/output/step07_vc_package"
AUDIT_PATH = ROOT / "stages/12_spec/analysis/stage12_completion_audit.txt"
SUMS_V2 = ROOT / "analysis/STAGE_00_TO_12_SHA256SUMS.txt"
MAN_V2 = ROOT / "analysis/reproducibility_manifest_v2.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_cmd(args):
    p = subprocess.run(args, cwd=ROOT, capture_output=True, text=True)
    return p.returncode, p.stdout.strip(), p.stderr.strip()


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    AUDIT_PATH.parent.mkdir(parents=True, exist_ok=True)

    # 1. .gitignore & junk audit
    gitignore_text = (ROOT / ".gitignore").read_text(encoding="utf-8")
    req_patterns = [".DS_Store", "__MACOSX/", "TRIAL/", "databases/", "*.fna", "*.pdb", "*.log"]
    missing_patterns = [pat for pat in req_patterns if pat not in gitignore_text]

    _, ls_files_out, _ = run_cmd(["git", "ls-files"])
    tracked_files = ls_files_out.splitlines() if ls_files_out else []
    tracked_junk = [f for f in tracked_files if re.search(r"(^|/)TRIAL/|__MACOSX|\.DS_Store$", f)]

    trial_dirs = sorted(str(p.relative_to(ROOT)) for p in ROOT.rglob("TRIAL") if p.is_dir())
    macosx_dirs = sorted(str(p.relative_to(ROOT)) for p in ROOT.rglob("__MACOSX") if p.is_dir())
    ds_files = sorted(str(p.relative_to(ROOT)) for p in ROOT.rglob(".DS_Store") if p.is_file())
    unignored_ds = [f for f in ds_files if run_cmd(["git", "check-ignore", "-q", f])[0] != 0]

    # 2. Stage 3 immutability
    old_sums = {}
    for line in (ROOT / "analysis/STAGE_03_TO_09_SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        parts = line.split(None, 1)
        if len(parts) == 2:
            old_sums[parts[1].strip()] = parts[0].strip()
    s3_tracked = [k for k in sorted(old_sums) if k.startswith("stages/03_screens/")]
    s3_ok_count = sum(1 for k in s3_tracked if (ROOT / k).exists() and sha256_file(ROOT / k) == old_sums[k])
    vfdb_ok = (len(s3_tracked) == 3 and s3_ok_count == 3)
    amr_stub = ROOT / "code/stage03/stage03_step03_amr_diamond.py"
    amr_stub_note = "0-byte empty stub (untouched per user; excluded from manifest)" if (amr_stub.exists() and amr_stub.stat().st_size == 0) else ("ABSENT" if not amr_stub.exists() else f"NONEMPTY:{amr_stub.stat().st_size}")
    no_amr = not (ROOT / "stages/03_screens/output/step03_amr_and_safety").exists() and (not amr_stub.exists() or amr_stub.stat().st_size == 0)

    old_mismatches = []
    for rel, exp in sorted(old_sums.items()):
        p = ROOT / rel
        if not p.exists():
            old_mismatches.append(f"MISSING:{rel}")
        elif sha256_file(p) != exp:
            old_mismatches.append(f"UPDATED:{rel}")

    # 3. Forbidden wording guard across Stage 12 outputs
    dt_violations = []
    for p in sorted((ROOT / "stages/12_spec/output").rglob("*")):
        if p.is_file() and p.suffix in (".md", ".tsv", ".txt"):
            txt = p.read_text(encoding="utf-8")
            for idx, line in enumerate(txt.splitlines(), 1):
                if re.search(r"digital\s+twin", line, re.I):
                    dt_violations.append(f"{p.relative_to(ROOT)}:{idx}: {line[:100]}")

    # 4. Write hygiene MD FIRST (so it can be hashed too — without self-reference!)
    _, git_head, _ = run_cmd(["git", "rev-parse", "HEAD"])
    _, git_branch, _ = run_cmd(["git", "branch", "--show-current"])
    _, git_stat, _ = run_cmd(["git", "status", "--short"])
    uncommitted_n = len(git_stat.splitlines()) if git_stat else 0

    # Complete globs across Stages 00-12
    include_globs = [
        "README.md",
        "REPRODUCIBILITY.md",
        "raw-data/SHA256SUMS.txt",
        "raw-data/SOURCE_PROVENANCE.txt",
        "config/*.json",
        "config/*.md",
        "code/envs/*.yml",
        "code/stage*/*.py",
        "code/visualizer/build.py",
        "code/stage11/stage11_dfba_walkthrough_v2.ipynb",
        "output/pipeline.html",
        "output/pipeline_flowchart.md",
        "output/pipeline_limitations_tracker.md",
        "analysis/stop_check_*.txt",
        "analysis/validation_status_matrix.*",
        "stages/00_modules/analysis/step07_stage0_completion_audit.txt",
        "stages/00_modules/output/step06_module_table_with_rule_header.md",
        "stages/01_genomes/output/step07_master_genome_inventory.tsv",
        "stages/01_genomes/analysis/step07_stage1_completion_audit.txt",
        "stages/02_capability/output/step08_carrier_sets.tsv",
        "stages/02_capability/output/step08_m5_physiology_flags.tsv",
        "stages/02_capability/output/step08_m6b_eet_machinery.tsv",
        "stages/03_screens/analysis/step02_vfdb_audit.txt",
        "stages/03_screens/output/step02_vfdb/*.tsv",
        "stages/04_filter/output/step02_temperature_split.tsv",
        "stages/04_filter/output/step03_ph_salinity_check.tsv",
        "stages/04_filter/output/step05_kinetics_h2_acetate.tsv",
        "stages/04_filter/output/step06_stage3_flags_status.tsv",
        "stages/04_filter/output/step07_candidate_consortia.tsv",
        "stages/04_filter/output/step08_exclusion_ledger.tsv",
        "stages/05_gems/output/step09_remediated/step09_final_18_models_manifest.tsv",
        "stages/05_gems/output/step09_remediated/step09_exchange_id_map_18_models_v2.tsv",
        "stages/05_gems/analysis/step09_remediation_audit.txt",
        "stages/06_qc/output/step06b_polished/*.xml",
        "stages/06_qc/output/step06b_memote_final/*.html",
        "stages/06_qc/output/step06b_memote_final/step06b_memote_final_comparison.tsv",
        "stages/07_baseline/output/step04_auxotrophy/step04_auxotrophy_summary_18.tsv",
        "stages/07_baseline/output/step05_syntrophy/step05_obligate_syntrophy_flags.tsv",
        "stages/07_baseline/output/step06_deep_solve/step06_aux_ko_crosscheck_28.tsv",
        "stages/07_baseline/output/step06_deep_solve/step03b_equilibrator_dg_35C_55C.tsv",
        "stages/08_pairs_dg/output/step04_dg/step04_diet_half_reactions_35C_55C.tsv",
        "stages/08_pairs_dg/output/step06_resolved/step06_pair_decisions_resolved.tsv",
        "stages/08_pairs_dg/output/step06_resolved/step06_thermo_operating_box.tsv",
        "stages/08_pairs_dg/output/step06_resolved/step06_vant_hoff_55C_comparison.tsv",
        "stages/09_gate2/output/step02_community_models/*.xml",
        "stages/09_gate2/output/step02_community_models/step02_pycomo_manifest.tsv",
        "stages/09_gate2/output/step02_community_models/step02_pycomo_manifest_v2.tsv",
        "stages/09_gate2/output/step02_community_models/step02_pycomo_manifest_v2.md",
        "stages/09_gate2/output/step04_tier_b/step04_diet_vs_miet_crossover.tsv",
        "stages/09_gate2/output/step04_tier_b/step04_lhs_200_summary.tsv",
        "stages/09_gate2/output/step05_loo/step05_loo_members_detail.tsv",
        "stages/09_gate2/output/step05_loo/step05_loo_robustness_core51.tsv",
        "stages/09_gate2/output/step06_cci/step06_cci_scores_core51.tsv",
        "stages/09_gate2/output/step08_validity/step08_validity_tests.tsv",
        "stages/09_gate2/output/step09_gate2/step09_gate2_member_checks.tsv",
        "stages/09_gate2/output/step10_resolved/step10_*.tsv",
        "stages/09_gate2/output/step11_repaired/step11_*.tsv",
        "stages/09_gate2/output/step12_resolved/*.tsv",
        "stages/09_gate2/output/step12_resolved/*.md",
        "stages/09_gate2/analysis/step12_resolution_audit.txt",
        "stages/10_diet_structure/output/step03_foldseek/step10_03_foldseek_per_protein.tsv",
        "stages/10_diet_structure/output/step04_metrics/step10_04_*.tsv",
        "stages/10_diet_structure/output/step05_competence/step10_05_diet_competence_calls.tsv",
        "stages/10_diet_structure/analysis/stage10_completion_audit.txt",
        "stages/11_dynamics/input/stage11_config.json",
        "stages/11_dynamics/output/step07_remediated/*.tsv",
        "stages/11_dynamics/output/step07_remediated/*.md",
        "stages/11_dynamics/output/step07_remediated/timecourses_v2/*.csv",
        "stages/11_dynamics/output/step08_independent_validation/*.tsv",
        "stages/11_dynamics/output/step08_independent_validation/*.md",
        "stages/11_dynamics/analysis/step08_independent_validation_audit.txt",
        "stages/11_dynamics/output/step09_smooth_thermo/*.tsv",
        "stages/11_dynamics/output/step09_smooth_thermo/*.md",
        "stages/11_dynamics/analysis/step09_smooth_thermo_audit.txt",
        "code/reports/build_final_results_pdf.py",
        "stages/12_spec/output/step01_members_roles/*",
        "stages/12_spec/output/step02_interactions/*",
        "stages/12_spec/output/step03_risks/*",
        "stages/12_spec/output/step04_ranges/*",
        "stages/12_spec/output/step05_specification/*",
        "stages/12_spec/output/step06_falsification/*",
        "stages/12_spec/output/step07_vc_package/step12_07_git_hygiene_audit.md",
        "stages/12_spec/analysis/step01_members_roles_audit.txt",
        "stages/12_spec/analysis/step02_interactions_audit.txt",
        "stages/12_spec/analysis/step03_risk_register_audit.txt",
        "stages/12_spec/analysis/step04_ranges_envelopes_audit.txt",
        "stages/12_spec/analysis/step05_specification_audit.txt",
        "stages/12_spec/analysis/step06_falsification_audit.txt",
    ]

    # Placeholder hygiene file written before hashing so hash captures final content
    # (count/rc written in completion audit & manifest v2 to avoid circular self-hash!)
    hyg_lines = [
        "# Stage 12 — Step 12.7: Version-Control Hygiene & Reproducibility Package (v2 Remediated)",
        "",
        "> **Designation:** Preliminary in-silico consortium design, pending experimental calibration.",
        f"> **Generated (UTC):** `{datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}` | **Git commit/push executed:** **`NO`**",
        "",
        "## Hygiene & Integrity Checks",
        f"- **`.gitignore` required patterns present:** `{len(req_patterns)-len(missing_patterns)}/{len(req_patterns)}` (missing: `{missing_patterns or 'NONE'}`)",
        f"- **`TRIAL/` dirs:** `{len(trial_dirs)}` | **`__MACOSX/` dirs:** `{len(macosx_dirs)}` | **`.DS_Store` files:** `{len(ds_files)}` (unignored: **`{len(unignored_ds)}`**) | **Tracked junk:** **`{len(tracked_junk)}`**",
        f"- **Stage 3 immutability (`3/3` VFDB TSV hashes match):** `vfdb_ok={vfdb_ok}` (`{s3_ok_count}/{len(s3_tracked)}`), `no_amr={no_amr}`, `stage03_step03_amr_diamond.py={amr_stub_note}`",
        f"- **Prior `STAGE_03_TO_09_SHA256SUMS.txt` delta (preserved untouched):** `{old_mismatches}`",
        f"- **Wording check (zero forbidden wording hits across Stage 12 outputs):** **`{len(dt_violations)}`**",
        f"- **Git state:** `branch={git_branch}`, `HEAD={git_head}`, uncommitted entries = **`{uncommitted_n}`**",
        "- **Expanded `STAGE_00_TO_12_SHA256SUMS.txt` scope:** ALL non-empty `code/stage*/*.py` scripts, `code/reports/build_final_results_pdf.py`, `code/envs/*.yml`, `raw-data/{SHA256SUMS.txt,SOURCE_PROVENANCE.txt}`, `18` single-strain SBMLs, `18` `MEMOTE` HTML reports, `20` `PyCoMo` community SBMLs (11/11 portfolio), `29` Stage 11b CSVs, Stage 9.12/10.3/11c gap-fix outputs, `README.md`, `REPRODUCIBILITY.md`, `output/pipeline.html`, trackers, and all Stage 12 deliverables (exact verified count recorded in [stage12_completion_audit.txt](../../analysis/stage12_completion_audit.txt) and [reproducibility_manifest_v2.json](../../../../analysis/reproducibility_manifest_v2.json)).",
        "- **Excluded intentionally (non-circularity & Stage 3 rule):** `code/stage03/stage03_step03_amr_diamond.py` (`0`-byte stub, untouched) and `step12_07_deliverables_inventory.tsv` (generated from this manifest).",
        "",
    ]
    (OUT_DIR / "step12_07_git_hygiene_audit.md").write_text("\n".join(hyg_lines), encoding="utf-8")

    files_to_hash = sorted({
        p for pat in include_globs for p in ROOT.glob(pat)
        if p.is_file() and p.stat().st_size > 0 and p != amr_stub
    })
    sum_lines = []
    inv_rows = []
    for p in files_to_hash:
        rel = str(p.relative_to(ROOT))
        digest = sha256_file(p)
        sum_lines.append(f"{digest}  {rel}")
        inv_rows.append({"path": rel, "bytes": p.stat().st_size, "sha256_16": digest[:16], "sha256_full": digest})
    SUMS_V2.write_text("\n".join(sum_lines) + "\n", encoding="utf-8")

    rc_chk, chk_out, _ = run_cmd(["shasum", "-a", "256", "-c", str(SUMS_V2.relative_to(ROOT))])
    n_verified_ok = sum(1 for ln in chk_out.splitlines() if ln.endswith(": OK"))

    with (OUT_DIR / "step12_07_deliverables_inventory.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["path", "bytes", "sha256_16", "sha256_full"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(inv_rows)

    man = json.loads((ROOT / "analysis/reproducibility_manifest.json").read_text(encoding="utf-8"))
    man["generated_utc"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    man["manifest_version"] = "v2_remediated_stages_00_to_12"
    man["git_head"] = git_head
    man["git_branch"] = git_branch
    man["uncommitted_entry_count"] = uncommitted_n
    man["uncommitted_stages"] = [
        "03_screens", "04_filter", "05_gems", "06_qc", "07_baseline",
        "08_pairs_dg", "09_gate2", "10_diet_structure", "11_dynamics", "12_spec",
    ]
    if "analysis/STAGE_00_TO_12_SHA256SUMS.txt" not in man["checksum_manifests"]:
        man["checksum_manifests"].append("analysis/STAGE_00_TO_12_SHA256SUMS.txt")
    man["stage12_designation"] = "Preliminary in-silico consortium design, pending experimental calibration"
    man["stage12_checksum_file_count"] = len(inv_rows)
    man["stage12_checksum_verified_ok"] = n_verified_ok
    man["stage12_excluded_files"] = ["code/stage03/stage03_step03_amr_diamond.py (0-byte untouched stub)", "stages/12_spec/output/step07_vc_package/step12_07_deliverables_inventory.tsv (self-index)"]
    man["stage03_09_snapshot_delta_expected"] = old_mismatches
    MAN_V2.write_text(json.dumps(man, indent=2) + "\n", encoding="utf-8")

    # Verify breakdown counts inside manifest!
    rels = [r["path"] for r in inv_rows]
    n_py = sum(1 for r in rels if r.startswith("code/stage") and r.endswith(".py"))
    n_html = sum(1 for r in rels if "step06b_memote_final/" in r and r.endswith(".html"))
    n_pycomo = sum(1 for r in rels if "step02_community_models/" in r and r.endswith(".xml"))
    n_xml_s6 = sum(1 for r in rels if "step06b_polished/" in r and r.endswith(".xml"))
    n_csv11 = sum(1 for r in rels if "timecourses_v2/" in r and r.endswith(".csv"))

    step_audits_ok = all((ROOT / "stages/12_spec/analysis" / name).exists() for name in [
        "step01_members_roles_audit.txt", "step02_interactions_audit.txt",
        "step03_risk_register_audit.txt", "step04_ranges_envelopes_audit.txt",
        "step05_specification_audit.txt", "step06_falsification_audit.txt",
    ])
    overall_ok = (
        step_audits_ok and len(missing_patterns) == 0 and len(tracked_junk) == 0
        and len(unignored_ds) == 0 and vfdb_ok and no_amr and len(dt_violations) == 0
        and rc_chk == 0 and n_verified_ok == len(inv_rows)
        and n_html == 18 and n_pycomo == 20 and n_xml_s6 == 18 and n_csv11 == 29
    )
    verdict = "COMPLETE_PRELIMINARY_DESIGN_PENDING_CALIBRATION" if overall_ok else "FAIL_CHECK_AUDIT"

    audit = [
        "Stage 12 — Final Completion & VC Hygiene Audit (v2 Remediated)",
        "==============================================================",
        f"Timestamp (UTC): {datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}",
        "Designation: Preliminary in-silico consortium design, pending experimental calibration",
        f"Steps 12.1-12.6 audits present: {step_audits_ok}",
        f".gitignore complete: {len(missing_patterns) == 0} | Tracked junk: {len(tracked_junk)} | Unignored .DS_Store: {len(unignored_ds)}",
        f"Stage 3 untouched ({s3_ok_count}/{len(s3_tracked)} VFDB hashes match + no AMR outputs): vfdb_ok={vfdb_ok}, no_amr={no_amr}, stub={amr_stub_note}",
        f"STAGE_00_TO_12_SHA256SUMS.txt verified: {n_verified_ok}/{len(inv_rows)} (rc={rc_chk})",
        f"Included key artifacts: scripts={n_py}, s6_SBML={n_xml_s6}, MEMOTE_HTML={n_html}, PyCoMo_XML={n_pycomo}, Stage11b_CSV={n_csv11}",
        f"Forbidden wording hits: {len(dt_violations)}",
        f"Git commit/push run: NO (HEAD={git_head})",
        f"DYNAMIC STAGE 12 VERDICT: {verdict}",
    ]
    AUDIT_PATH.write_text("\n".join(audit) + "\n", encoding="utf-8")
    print("\n".join(audit))
    if not overall_ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
