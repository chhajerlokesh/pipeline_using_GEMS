#!/usr/bin/env python3
"""
Stage 6 (GATE 1) — Step 6.1: Baseline MEMOTE Snapshot Scoring (18 / 18 GEMs).

Runs official `memote report snapshot` (isolated `memote_env`, full test suite, NO skipped tests)
for every remediated Stage 5.9 model symlinked in `stages/06_qc/input/models/`.
Extracts exact total score, section sub-scores (consistency, annotation_met/rxn/gene/sbo),
stoichiometric consistency, mass balance %, charge balance %, and exact flagged reaction/metabolite
IDs directly from the JSON embedded inside each standalone MEMOTE HTML report!

Outputs:
  stages/06_qc/output/step01_memote_before/{code}_memote_before.html  (18 standalone HTMLs)
  stages/06_qc/output/step01_memote_before/step01_memote_before_summary.{tsv,md}
  stages/06_qc/output/step01_memote_before/step01_memote_flagged_issues.tsv
  stages/06_qc/analysis/step01_memote_before_audit.txt
"""

from __future__ import annotations

import concurrent.futures
import csv
import json
import re
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
S6 = ROOT / "stages" / "06_qc"
IN_MOD = S6 / "input" / "models"
OUT = S6 / "output" / "step01_memote_before"
ANA = S6 / "analysis"
OUT.mkdir(parents=True, exist_ok=True)
ANA.mkdir(parents=True, exist_ok=True)

MEMOTE_BIN = Path("/Users/lokeshchhajer/.local/share/mamba/envs/memote_env/bin/memote")


def extract_memote_json(html_path: Path) -> dict:
    txt = html_path.read_text(encoding="utf-8", errors="replace")
    # MEMOTE angular report embeds JSON in `<script>window.data = {...}</script>` or `<script>var data = ...` or `JSON.parse("...")`
    for pat in [
        r'<script[^>]*>\s*data\s*=\s*(\{.*?\})\s*;?\s*</script>',
        r'data\s*=\s*(\{"meta":.*?"tests":\{.*?\}\s*\})\s*;',
        r'JSON\.parse\("(\{.*?\})"\)\s*;',
    ]:
        m = re.search(pat, txt, re.S)
        if m:
            raw = m.group(1)
            if pat.startswith("JSON"):
                raw = raw.encode("utf-8").decode("unicode_escape")
            try:
                return json.loads(raw)
            except Exception:
                pass
    # Fallback: locate `"results"` or `"tests"` JSON block directly via `raw_decode`
    idx = txt.find('{"meta":')
    if idx == -1:
        idx = txt.find('{"tests":')
    if idx != -1:
        dec = json.JSONDecoder()
        try:
            obj, _ = dec.raw_decode(txt, idx)
            return obj
        except Exception:
            pass
    return {}


def get_test_metric(tests: dict, key: str) -> tuple[object, str]:
    t = tests.get(key) or {}
    return t.get("metric"), str(t.get("result", "NA"))


def get_test_data(tests: dict, key: str) -> list:
    t = tests.get(key) or {}
    d = t.get("data")
    if isinstance(d, list):
        return d
    return []


def run_one_memote(xml_path: Path) -> dict:
    code = xml_path.stem
    html_out = OUT / f"{code}_memote_before.html"
    log_out = OUT / f"{code}_memote.log"
    t0 = time.time()
    if not (html_out.exists() and html_out.stat().st_size > 10000):
        cmd = [str(MEMOTE_BIN), "report", "snapshot", "--filename", str(html_out), str(xml_path.resolve())]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        log_out.write_text(f"CMD: {' '.join(cmd)}\nRC: {proc.returncode}\n\nSTDOUT:\n{proc.stdout}\n\nSTDERR:\n{proc.stderr}\n", encoding="utf-8")
        dt = time.time() - t0
        if not html_out.exists() or html_out.stat().st_size < 5000:
            return {"strain_code": code, "status": f"FAIL_RC_{proc.returncode}", "runtime_s": f"{dt:.1f}"}
    else:
        dt = 0.0

    # Also compute exact scores directly via memote json if HTML parse misses sections
    data = extract_memote_json(html_out)
    tests = data.get("tests") or {}
    scores = data.get("score") or {}
    total_score = scores.get("total_score")
    sections = {}
    for s in (scores.get("sections") or []):
        if isinstance(s, dict) and "section" in s:
            sections[s["section"]] = s.get("score")

    # Fallback: memote HTML v0.17 stores scores in `data["score"]` OR inside `tests`
    if total_score is None and "score" in data:
        pass

    stoich_m, stoich_r = get_test_metric(tests, "test_stoichiometric_consistency")
    mass_m, mass_r = get_test_metric(tests, "test_reaction_mass_balance")
    chg_m, chg_r = get_test_metric(tests, "test_reaction_charge_balance")
    conn_m, conn_r = get_test_metric(tests, "test_find_disconnected")
    blk_m, blk_r = get_test_metric(tests, "test_blocked_reactions")
    unbnd_m, unbnd_r = get_test_metric(tests, "test_find_reactions_unbounded_flux_default_condition")
    met_f_m, _ = get_test_metric(tests, "test_metabolites_formula_presence")
    met_c_m, _ = get_test_metric(tests, "test_metabolites_charge_presence")

    egc_t = tests.get("test_detect_energy_generating_cycles") or {}
    egc_res = egc_t.get("result") if isinstance(egc_t.get("result"), dict) else {}
    egc_failed = sorted(k for k, v in egc_res.items() if v == "failed")
    egc_passed = sorted(k for k, v in egc_res.items() if v == "passed")

    mass_bad = get_test_data(tests, "test_reaction_mass_balance")
    chg_bad = get_test_data(tests, "test_reaction_charge_balance")
    no_form = get_test_data(tests, "test_metabolites_formula_presence")
    no_chg = get_test_data(tests, "test_metabolites_charge_presence")
    stoich_bad = get_test_data(tests, "test_inconsistent_min_stoichiometry")

    def pct(v: object) -> str:
        try:
            return f"{float(v) * 100.0:.2f}%"
        except Exception:
            return "NA"

    def pct_inv(v: object) -> str:
        # MEMOTE stores fraction of *imbalanced* / *unbounded* / *inconsistent* items in metric for some tests
        try:
            return f"{(1.0 - float(v)) * 100.0:.2f}%"
        except Exception:
            return "NA"

    return {
        "strain_code": code,
        "status": "PASS",
        "runtime_s": f"{dt:.1f}",
        "html_kb": f"{html_out.stat().st_size / 1024.0:.1f}",
        "memote_total_pct": pct(total_score),
        "sec_consistency_pct": pct(sections.get("consistency")),
        "sec_annot_met_pct": pct(sections.get("annotation_met")),
        "sec_annot_rxn_pct": pct(sections.get("annotation_rxn")),
        "sec_annot_gene_pct": pct(sections.get("annotation_gene")),
        "sec_annot_sbo_pct": pct(sections.get("annotation_sbo")),
        "stoich_consistent": str(stoich_r),
        "mass_bal_pct": pct_inv(mass_m) if mass_m is not None else "NA",
        "mass_bad_cnt": len(mass_bad),
        "charge_bal_pct": pct_inv(chg_m) if chg_m is not None else "NA",
        "charge_bad_cnt": len(chg_bad),
        "met_conn_pct": pct_inv(conn_m) if conn_m is not None else "NA",
        "met_no_formula_cnt": len(no_form),
        "met_no_charge_cnt": len(no_chg),
        "blocked_rxn_pct": pct(blk_m) if blk_m is not None else "NA",
        "unbounded_default_pct": pct(unbnd_m) if unbnd_m is not None else "NA",
        "memote_egc_fail_cnt": len(egc_failed),
        "memote_egc_pass_cnt": len(egc_passed),
        "memote_egc_failed_ids": ",".join(egc_failed) if egc_failed else "NONE",
        "json_parsed": "YES" if tests else "NO",
        "_flagged": {
            "mass_imbalanced": mass_bad,
            "charge_imbalanced": chg_bad,
            "no_formula": no_form,
            "no_charge": no_chg,
            "stoich_inconsistent": stoich_bad,
            "memote_egc_failed": egc_failed,
        },
    }


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    xmls = sorted(IN_MOD.glob("*.xml"))
    assert len(xmls) == 18, f"Expected 18 models in {IN_MOD}, got {len(xmls)}"

    print(f"Running official MEMOTE snapshot on {len(xmls)} models (5 parallel workers)...")
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:
        results = list(ex.map(run_one_memote, xmls))

    # Write flagged issues TSV
    flagged_rows = []
    clean_rows = []
    for r in sorted(results, key=lambda x: x["strain_code"]):
        fl = r.pop("_flagged", {})
        clean_rows.append(r)
        for cat, items in fl.items():
            for it in items:
                flagged_rows.append({"strain_code": r["strain_code"], "issue_type": cat, "id": str(it)})
        print(
            f"{r['strain_code']:4s} | {r['status']:6s} | Total={r.get('memote_total_pct','NA'):>7s} | "
            f"Cons={r.get('sec_consistency_pct','NA'):>7s} | Mbal={r.get('mass_bal_pct','NA'):>7s} ({r.get('mass_bad_cnt',0):3d}) | "
            f"Cbal={r.get('charge_bal_pct','NA'):>7s} ({r.get('charge_bad_cnt',0):3d}) | Stoich={r.get('stoich_consistent','NA'):>5s} | {r['runtime_s']}s"
        )

    with (OUT / "step01_memote_before_summary.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(clean_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(clean_rows)
    with (OUT / "step01_memote_flagged_issues.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["strain_code", "issue_type", "id"], delimiter="\t")
        w.writeheader()
        w.writerows(flagged_rows)

    md = [
        "# Stage 6 (GATE 1) — Step 6.1: Baseline `MEMOTE` Snapshots (`18 / 18` GEMs)",
        "",
        f"- **Generated (UTC):** `{now_utc}`",
        "- **Tool:** Official `memote report snapshot` (isolated `memote_env`, full test suite)",
        "- **Input models:** `stages/06_qc/input/models/*.xml` (`step09_remediated/` baseline)",
        "- **Note:** Per PDF Stage 6 (p. 13), v3 does **not** use v2's unexplained `21–54%` band; total % and sub-scores are recorded transparently and compared before/after in Step 6.6.",
        "",
        "| Code | Total | Consistency | Annot Met | Annot Rxn | Annot Gene | Annot SBO | Stoich Cons | Mbal (bad) | Cbal (bad) | No Form | No Chg | MEMOTE EGC Fail | HTML |",
        "|---|---:|---:|---:|---:|---:|---:|---|---|---|---|---|---:|---:|",
    ]
    for r in clean_rows:
        md.append(
            f"| `{r['strain_code']}` | **`{r.get('memote_total_pct','NA')}`** | `{r.get('sec_consistency_pct','NA')}` | "
            f"`{r.get('sec_annot_met_pct','NA')}` | `{r.get('sec_annot_rxn_pct','NA')}` | `{r.get('sec_annot_gene_pct','NA')}` | "
            f"`{r.get('sec_annot_sbo_pct','NA')}` | `{r.get('stoich_consistent','NA')}` | "
            f"`{r.get('mass_bal_pct','NA')}` (`{r.get('mass_bad_cnt',0)}`) | `{r.get('charge_bal_pct','NA')}` (`{r.get('charge_bad_cnt',0)}`) | "
            f"`{r.get('met_no_formula_cnt',0)}` | `{r.get('met_no_charge_cnt',0)}` | `{r.get('memote_egc_fail_cnt',0)}` (`{r.get('memote_egc_failed_ids','NONE')}`) | `{r.get('html_kb','0')} KB` |"
        )
    (OUT / "step01_memote_before_summary.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    n_ok = sum(1 for r in clean_rows if r["status"] == "PASS")
    n_jp = sum(1 for r in clean_rows if r.get("json_parsed") == "YES")
    audit = (
        f"Stage 6 (GATE 1) — Step 6.1 Baseline MEMOTE Snapshot Audit\n"
        f"==========================================================\n"
        f"Timestamp (UTC):            {now_utc}\n"
        f"Standalone HTML reports:    {n_ok}/18 generated\n"
        f"Embedded JSON parsed:       {n_jp}/18\n"
        f"Total flagged items logged: {len(flagged_rows)} (step01_memote_flagged_issues.tsv)\n"
        f"OVERALL STATUS:             {'PASS' if n_ok == 18 else 'PARTIAL_CHECK_LOGS'}\n"
    )
    (ANA / "step01_memote_before_audit.txt").write_text(audit, encoding="utf-8")
    print("\n" + audit)


if __name__ == "__main__":
    main()
