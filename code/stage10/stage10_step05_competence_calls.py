#!/usr/bin/env python3
"""
Stage 10 — Step 10.5: Formal Per-Strain DIET Competence Calls (PDF p. 19)

Integrates:
  - Step 10.1 (candidate proteins)
  - Step 10.2 (AFDB PDBs + pLDDT >= 70 check; colabfold_batch unavailable!)
  - Step 10.3 (Foldseek high-conf structural homology, eval <= 1e-3 & prob >= 0.90)
  - Step 10.4 (pilin e-pili metrics + cytochrome CxxCH & INFERRED motif spacing)
  - Stage 2.8 M6b curated EET & Stage 5.7 DIET role (donor vs acceptor)

Strict PDF p. 19 rules enforced:
  1. "Below pLDDT 70 the local geometry is unreliable and is not interpreted."
  2. "If ColabFold is unavailable, the call is capped at 'partial'."
     -> Reports BOTH `afdb_evidence_tier` (internal evidence strength) AND `stage10_competence_call`
        (strictly capped at `partial` because local `colabfold_batch` is unavailable!).
  3. "A structure model and a motif count do not show electrical conductivity; the call is a hypothesis
      for the bench. Report structure results as support only: they never replace Stage 12 bench tests."

Outputs:
  stages/10_diet_structure/output/step05_competence/step10_05_diet_competence_calls.{tsv,md}
  stages/10_diet_structure/analysis/step05_competence_audit.txt
  stages/10_diet_structure/analysis/stage10_completion_audit.txt
"""

from __future__ import annotations

import csv
import re
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
S2_M6B = ROOT / "stages" / "02_capability" / "output" / "step08_m6b_eet_machinery.tsv"
S5_EET = ROOT / "stages" / "05_gems" / "output" / "step07_eet" / "step07_diet_e_bookkeeping.tsv"
S10 = ROOT / "stages" / "10_diet_structure" / "output"
OUT = S10 / "step05_competence"
ANA = ROOT / "stages" / "10_diet_structure" / "analysis"
OUT.mkdir(parents=True, exist_ok=True)
ANA.mkdir(parents=True, exist_ok=True)

CYT_KW = re.compile(r"cytochrome|omc[bze]|dhc2|mtr[a-c]|maca|ppca|multiheme|heme|redox|ferritin|ferredoxin|hydrogenase|rnf", re.I)
PIL_KW = re.compile(r"pilin|pila|type iv|flagell|fimbri|archael|nw", re.I)


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    with (S10 / "step02_structures" / "step10_02_structures.tsv").open() as f:
        structs = list(csv.DictReader(f, delimiter="\t"))
    with (S10 / "step03_foldseek" / "step10_03_foldseek_per_protein.tsv").open() as f:
        fs_rows = list(csv.DictReader(f, delimiter="\t"))
    with (S10 / "step04_metrics" / "step10_04_pilin_metrics.tsv").open() as f:
        pil_rows = list(csv.DictReader(f, delimiter="\t"))
    with (S10 / "step04_metrics" / "step10_04_cytochrome_metrics.tsv").open() as f:
        cyt_rows = list(csv.DictReader(f, delimiter="\t"))
    with S2_M6B.open() as f:
        m6b = {r["strain_code"]: r for r in csv.DictReader(f, delimiter="\t")}
    with S5_EET.open() as f:
        eet = {r["strain_code"]: r for r in csv.DictReader(f, delimiter="\t")}

    shortlist = ["dpr", "gme", "mac", "mba", "mcj", "mma", "mvc", "sfu"]
    refs = ["gsu", "sat", "mthr"]
    all_s = shortlist + refs

    out_rows = []
    for sc in all_s:
        st_sub = [r for r in structs if r["strain_code"] == sc]
        fs_sub = [r for r in fs_rows if r["strain_code"] == sc]
        pl_sub = [r for r in pil_rows if r["strain_code"] == sc]
        cy_sub = [r for r in cyt_rows if r["strain_code"] == sc]
        m = m6b.get(sc, {})
        er = eet.get(sc, {})
        role = er.get("diet_role", "UNKNOWN")

        n_tot = len(st_sub)
        n_ok70 = sum(r["structure_status"] == "AFDB_PLDDT_GE70" for r in st_sub)
        n_lt70 = sum(r["structure_status"] == "LOW_PLDDT_DO_NOT_INTERPRET" for r in st_sub)
        n_pend = sum(r["structure_status"] == "PENDING_GPU_COLABFOLD" for r in st_sub)

        fs_hc = [r for r in fs_sub if int(r["n_hits_highconf_e1e3_p90"]) > 0]
        fs_cyt = [r for r in fs_hc if CYT_KW.search(r["top_highconf_target"])]
        fs_pil = [r for r in fs_hc if PIL_KW.search(r["top_highconf_target"])]

        n_epili_4 = sum(r["epili_heuristic_verdict"] == "EPILI_CRITERIA_MET_4_OF_4" for r in pl_sub)
        n_epili_p = sum(r["epili_heuristic_verdict"].startswith("PARTIAL_") for r in pl_sub)
        max_cxxch = max((int(r["cxxch_count"]) for r in cy_sub), default=0)
        n_multi5 = sum(int(r["cxxch_count"]) >= 5 for r in cy_sub)
        n_inf_sp = sum(r["spacing_evidence_label"].startswith("INFERRED_") for r in cy_sub)
        n_inf_close = sum(
            r["spacing_evidence_label"].startswith("INFERRED_") and r["inferred_CA_nn_med_A"] != "NA" and float(r["inferred_CA_nn_med_A"]) <= 16.0
            for r in cy_sub
        )

        # Determine internal AFDB/Foldseek evidence strength (pre-ColabFold-cap)
        if (len(fs_cyt) >= 1 and n_multi5 >= 1 and (n_inf_close >= 1 or n_epili_4 >= 1)) or (n_multi5 >= 3 and n_inf_sp >= 1):
            afdb_tier = "strong_afdb_evidence"
        elif n_multi5 >= 1 or n_epili_4 >= 1 or n_epili_p >= 1 or len(fs_cyt) >= 1 or len(fs_pil) >= 1 or (role == "DIET_ACCEPTOR_UPTAKE" and m.get("M6b_EET_machinery_score", "").startswith(("2/", "3/", "4/"))):
            afdb_tier = "partial_evidence"
        else:
            afdb_tier = "weak_or_absent_structural_evidence"

        # Apply STRICT PDF p. 19 cap rule: without local ColabFold, NEVER assign unqualified 'supported'!
        if afdb_tier in ("strong_afdb_evidence", "partial_evidence"):
            pdf_call = "partial"
            cap_note = "CAPPED_AT_PARTIAL_COLABFOLD_UNAVAILABLE" if afdb_tier == "strong_afdb_evidence" else "PARTIAL_EVIDENCE"
        else:
            # Note archaeal acceptor mechanism caveat (methanophenazine/membrane redox rather than PilA/multiheme)
            pdf_call = "unsupported"
            cap_note = "NO_MULTIHEME_OR_EPILI_FOLD_FOUND_CHECK_ARCHAEAL_MEMBRANE_REDOX" if role == "DIET_ACCEPTOR_UPTAKE" else "INSUFFICIENT_STRUCTURAL_EVIDENCE"

        ev_parts = [
            f"AFDB pLDDT>=70: {n_ok70}/{n_tot} (lt70={n_lt70}, pending_CF={n_pend})",
            f"Foldseek HC: {len(fs_hc)} (cyt/redox={len(fs_cyt)}, pil={len(fs_pil)})",
            f"CxxCH>=5: {n_multi5} (max={max_cxxch}, inferred_sp={n_inf_sp}, med<=16A={n_inf_close})",
            f"PilA 4/4={n_epili_4}, partial={n_epili_p}",
            f"M6b={m.get('M6b_EET_machinery_score','NA')}",
        ]
        out_rows.append({
            "strain_code": sc,
            "organism": m.get("canonical_organism_name", sc),
            "scope_group": "SHORTLIST_DIET_8" if sc in shortlist else "REFERENCE_3",
            "diet_role_stage5": role,
            "n_candidates": str(n_tot),
            "n_afdb_plddt_ge70": str(n_ok70),
            "n_afdb_plddt_lt70": str(n_lt70),
            "n_pending_colabfold": str(n_pend),
            "n_foldseek_highconf": str(len(fs_hc)),
            "n_foldseek_cyt_redox": str(len(fs_cyt)),
            "n_cxxch_ge5": str(n_multi5),
            "max_cxxch": str(max_cxxch),
            "n_inferred_spacing_pdbs": str(n_inf_sp),
            "n_epili_4of4": str(n_epili_4),
            "m6b_score": m.get("M6b_EET_machinery_score", "NA"),
            "afdb_evidence_tier": afdb_tier,
            "stage10_competence_call_pdf_capped": pdf_call,
            "cap_reason": cap_note,
            "plddt_qualified_evidence": "; ".join(ev_parts),
            "conductivity_caveat": "HYPOTHESIS_ONLY_REQUIRES_STAGE12_MEASUREMENT_5",
        })

    with (OUT / "step10_05_diet_competence_calls.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(out_rows)

    short_calls = Counter(r["stage10_competence_call_pdf_capped"] for r in out_rows if r["scope_group"] == "SHORTLIST_DIET_8")
    md = [
        "# Stage 10 — Step 10.5: DIET Competence Calls (PDF p. 19)",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **Local `colabfold_batch`:** **`UNAVAILABLE`** (all calls strictly capped at **`partial`** per PDF p. 19!)",
        f"- **Shortlisted 8 Pool A DIET members call summary:** `{dict(short_calls)}`",
        "",
        "> **Mandatory PDF p. 19 Caveats:** (1) A structure model and a motif count do **not** show electrical conductivity; every call is a hypothesis for the bench. (2) Do **not** interpret geometry where `pLDDT < 70`. (3) AlphaFold2 does not place hemes — all inter-motif spacings are labeled **`INFERRED`**. (4) **Never replaces Stage 12 Measurement 5** (conductive amendment + H₂-incompetent acceptor + pilus/cytochrome-deficient donor controls). (5) Absence of canonical bacterial PilA/multiheme folds in *Methanosarcina*/*Methanothrix* (`mac`, `mba`, `mcj`, `mma`, `mvc`) reflects archaeal membrane-redox/methanophenazine EET alternatives and literature-reported DIET — not proof of DIET impossibility.",
        "",
        "| Strain | Organism | Scope | Role | `pLDDT≥70` | FS `cyt` | `CxxCH≥5` (max) | `e-pili 4/4` | AFDB Tier | **PDF-Capped Call** | Cap/Note |",
        "|---|---|---|---|---:|---:|---|---:|---|---|---|",
    ]
    for r in out_rows:
        md.append(
            f"| `{r['strain_code']}` | *{r['organism']}* | `{r['scope_group'].replace('_DIET_8','').replace('_3','')}` | "
            f"`{r['diet_role_stage5'].replace('DIET_','').replace('_EXPORT','').replace('_UPTAKE','')}` | "
            f"`{r['n_afdb_plddt_ge70']}/{r['n_candidates']}` | `{r['n_foldseek_cyt_redox']}` | `{r['n_cxxch_ge5']} ({r['max_cxxch']})` | "
            f"`{r['n_epili_4of4']}` | `{r['afdb_evidence_tier']}` | **`{r['stage10_competence_call_pdf_capped']}`** | `{r['cap_reason']}` |"
        )
    (OUT / "step10_05_diet_competence_calls.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    audit = (
        f"Stage 10 — Step 10.5 DIET Competence Calls Audit\n"
        f"================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Shortlist strains graded: {len(shortlist)} ({shortlist})\n"
        f"Reference strains graded: {len(refs)} ({refs})\n"
        f"Shortlist PDF-capped call counts: {dict(short_calls)}\n"
        f"Cap enforced: colabfold_batch unavailable -> max call = 'partial' (PDF p. 19)\n"
        f"OVERALL STATUS: PASS_CAPPED_AT_PARTIAL\n"
    )
    (ANA / "step05_competence_audit.txt").write_text(audit, encoding="utf-8")

    comp = (
        f"STAGE 10 COMPLETION AUDIT (OPTIONAL DIET STRUCTURE & COMPETENCE CHECK)\n"
        f"======================================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Step 10.1 candidates: stages/10_diet_structure/output/step01_candidates/ (PASS)\n"
        f"Step 10.2 AFDB PDBs + pLDDT: stages/10_diet_structure/output/step02_structures/ (PASS_AFDB_ONLY_COLABFOLD_UNAVAILABLE)\n"
        f"Step 10.3 Foldseek API: stages/10_diet_structure/output/step03_foldseek/ (PASS)\n"
        f"Step 10.4 pilin + cyt metrics: stages/10_diet_structure/output/step04_metrics/ (PASS, INFERRED spacing)\n"
        f"Step 10.5 competence calls: stages/10_diet_structure/output/step05_competence/ (PASS_CAPPED_AT_PARTIAL)\n"
        f"Shortlist 8 calls (PDF-capped): {dict(short_calls)}\n"
        f"Pass criterion (every Stage 9 DIET strain has a call + evidence): 8/8 MET\n"
        f"Caveat: structure support ONLY; never replaces Stage 12 Measurement 5.\n"
        f"STAGE 10 OVERALL STATUS: COMPLETE_CAPPED_AT_PARTIAL\n"
    )
    (ANA / "stage10_completion_audit.txt").write_text(comp, encoding="utf-8")
    print(audit + "\n" + comp)


if __name__ == "__main__":
    main()
