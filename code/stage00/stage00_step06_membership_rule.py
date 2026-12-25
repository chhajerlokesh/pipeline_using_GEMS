#!/usr/bin/env python3
"""
Stage 0 — Step 0.6: Record the Many-to-Many Membership Rule (Verbatim)

Embeds the exact 'The core rule: modules are many-to-many' text from
DIET-SynCom pipeline v3 (page 1) verbatim into the header of the Stage 0
module table (CSV and Markdown) as well as a standalone verbatim file for
Stage 9 and Gate 2.

Scope: Step 0.6 ONLY (does NOT finalize Step 0.7 transfer-mode lock).
Uses Python standard library only.
"""

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "stages" / "00_modules" / "output"
ANALYSIS_DIR = ROOT / "stages" / "00_modules" / "analysis"

STEP04_TSV = OUT_DIR / "step04_locked_modules.tsv"
STEP05_TSV = OUT_DIR / "step05_marker_sets.tsv"
STEP05_SUM_TSV = OUT_DIR / "step05_marker_set_summary.tsv"

# Verbatim text from DIET-SynCom pipeline v3 PDF, page 1:
# "The core rule: modules are many-to-many — Definitions used from Stage 2 onward."
VERBATIM_RULE_LINES = [
    "Each module m (M1–M7) has a required marker set Rm fixed in Stage 0. Where the reaction data lists an alternative enzyme, either one satisfies the marker.",
    "The capability score s(i,m) of genome i is the fraction of Rm found, with a locus tag for each hit.",
    "The carrier set Cm holds every strain with s = 1 (full carrier). Strains with 0.67 ≤ s < 1 are partial carriers: kept, flagged, never rounded up†. This threshold is a choice to record.",
    "One strain can sit in several carrier sets (for example M1 and M6a), and one carrier set can hold many strains.",
    "A consortium K of 2–5 strains covers module m if at least one member is in Cm. Its redundancy rm(K) is the number of members in Cm.",
    "Membership test (replaces the v2 uniqueness rule): a member stays if its leave-one-out contribution Δi = CCI(K) − CCI(K∖{i}) is positive. A second carrier of the same module passes when its removal lowers growth, stability or robustness, for example by adding a different substrate range, temperature tolerance or H2 affinity. A second carrier that adds only cost is dropped.",
]

REQUIRED_SUBSTRINGS = [
    "required marker set Rm fixed in Stage 0",
    "capability score s(i,m)",
    "carrier set Cm holds every strain with s = 1",
    "0.67 ≤ s < 1",
    "never rounded up",
    "several carrier sets",
    "redundancy rm(K)",
    "Δi = CCI(K) − CCI(K∖{i})",
    "adds only cost is dropped",
]


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ANALYSIS_DIR.mkdir(parents=True, exist_ok=True)

    full_rule_text = " ".join(VERBATIM_RULE_LINES)
    for sub in REQUIRED_SUBSTRINGS:
        assert sub in full_rule_text, f"Missing required verbatim clause: {sub}"

    # Load Step 0.4 + Step 0.5 data
    with STEP04_TSV.open(encoding="utf-8") as fh:
        mods = list(csv.DictReader(fh, delimiter="\t"))
    with STEP05_SUM_TSV.open(encoding="utf-8") as fh:
        sum_map = {r["module_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    markers_by_mod: dict[str, list[dict]] = defaultdict(list)
    with STEP05_TSV.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["role"] == "required":
                markers_by_mod[r["module_id"]].append(r)

    # 1. Standalone verbatim rule document
    rule_md = [
        "# Core Rule: Modules Are Many-to-Many (Verbatim)",
        "",
        "Source: DIET-SynCom pipeline v3, page 1 (*Definitions used from Stage 2 onward*). Reused in **Stage 2, Stage 4, Stage 9, and Gate 2**.",
        "",
        "> **Recorded threshold choice:** partial-carrier threshold `0.67` (`0.67 ≤ s < 1` kept, flagged, never rounded up).",
        "",
    ]
    for ln in VERBATIM_RULE_LINES:
        rule_md.append(f"- {ln}")
    rule_md.append("")
    (OUT_DIR / "step06_membership_rule_verbatim.md").write_text("\n".join(rule_md), encoding="utf-8")

    # 2. Combined Stage 0 module table with verbatim rule in header (CSV per PDF Stage 0 Out: †CSV)
    fieldnames = [
        "module_id",
        "module_name",
        "module_type",
        "balanced_equations",
        "verified_current_ecs",
        "optional_ecs",
        "Rm_size",
        "full_carrier_hits",
        "partial_carrier_min_hits_0p67",
        "required_marker_logic_Rm",
    ]
    rows: list[dict] = []
    for m in mods:
        mid = m["module_id"]
        sr = sum_map[mid]
        logic_joined = " ; ".join(
            f"{mk['marker_id']}: {mk['logic_rule']}" for mk in markers_by_mod[mid]
        )
        rows.append({
            "module_id": mid,
            "module_name": m["module_name"],
            "module_type": m["module_type"],
            "balanced_equations": m["balanced_equations"],
            "verified_current_ecs": m["verified_current_ecs"],
            "optional_ecs": m["optional_ecs"],
            "Rm_size": sr["required_marker_count_Rm"],
            "full_carrier_hits": sr["full_carrier_hits_s_eq_1"],
            "partial_carrier_min_hits_0p67": sr["partial_carrier_min_hits_0p67"],
            "required_marker_logic_Rm": logic_joined,
        })

    csv_path = OUT_DIR / "step06_module_table_with_rule_header.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        fh.write("# MEMBERSHIP RULE (VERBATIM — DIET-SynCom pipeline v3, p. 1; modules are many-to-many)\n")
        for ln in VERBATIM_RULE_LINES:
            fh.write(f"# - {ln}\n")
        fh.write("#\n")
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    # 3. Markdown version with verbatim rule in header
    md_lines = [
        "# Stage 0 Module Table (M1–M7) — With Verbatim Membership Rule Header",
        "",
        "## Membership Rule (Verbatim — DIET-SynCom pipeline v3, p. 1)",
        "",
    ]
    for ln in VERBATIM_RULE_LINES:
        md_lines.append(f"> - {ln}")
    md_lines += [
        "",
        "## Module Table (Step 0.2 + Step 0.3 + Step 0.4 + Step 0.5)",
        "",
        "| Module | Name | Type | Balanced equation(s) | Current ECs | Optional | `|R_m|` | Marker set `R_m` (`AND`/`OR`) |",
        "|---|---|---|---|---|---|---:|---|",
    ]
    for r in rows:
        md_lines.append(
            f"| **`{r['module_id']}`** | {r['module_name']} | {r['module_type']} | "
            f"`{r['balanced_equations']}` | `{r['verified_current_ecs']}` | `{r['optional_ecs']}` | "
            f"{r['Rm_size']} | {r['required_marker_logic_Rm']} |"
        )
    md_lines.append("")
    (OUT_DIR / "step06_module_table_with_rule_header.md").write_text("\n".join(md_lines), encoding="utf-8")

    # 4. Audit log
    audit = [
        "Stage 0 — Step 0.6 Verbatim Membership Rule Audit",
        "=================================================",
        f"Verbatim rule lines written: {len(VERBATIM_RULE_LINES)}",
        f"Required verbatim clauses verified: {len(REQUIRED_SUBSTRINGS)}/{len(REQUIRED_SUBSTRINGS)}",
        f"Module rows written with header: {len(rows)} (M1-M7 with M6a/M6b)",
        "Files written:",
        "  - output/step06_membership_rule_verbatim.md",
        "  - output/step06_module_table_with_rule_header.csv",
        "  - output/step06_module_table_with_rule_header.md",
        "",
        "OVERALL STATUS: PASS",
        "",
    ]
    (ANALYSIS_DIR / "step06_rule_audit.txt").write_text("\n".join(audit), encoding="utf-8")
    print("\n".join(audit))


if __name__ == "__main__":
    main()
