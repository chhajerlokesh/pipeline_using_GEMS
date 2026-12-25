#!/usr/bin/env python3
"""
Stage 0 — Step 0.4: Lock Fixed Module IDs (M1–M7, with M6a & M6b)

Merges:
  - stages/00_modules/output/step02_balanced_reactions.tsv
  - stages/00_modules/output/step03_ec_verification_kegg_metacyc.tsv

Assigns the 8 immutable module IDs reused in Stages 2, 4, 9, and 12:
  M1, M2, M3, M4, M5, M6a, M6b, M7

Explicitly excludes EC 1.2.99.6 (confirmed by both KEGG and MetaCyc 30.1 to
be aldehyde/carboxylate reductase, not formate hydrogenlyase) and records the
exclusion in analysis/step04_module_lock_audit.txt.

Scope: Step 0.4 ONLY (does NOT define final core/OR/AND marker sets R_m
[Step 0.5], paste the verbatim membership rule header [Step 0.6], or finalize
transfer-mode run config [Step 0.7]).

Uses Python standard library only.
"""

from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "stages" / "00_modules" / "output"
ANALYSIS_DIR = ROOT / "stages" / "00_modules" / "analysis"

STEP02_TSV = OUT_DIR / "step02_balanced_reactions.tsv"
STEP03_TSV = OUT_DIR / "step03_ec_verification_kegg_metacyc.tsv"

# Fixed module registry (matching PDF Stage 0 table, pp. 4–5).
# Current verified ECs only (legacy ECs already updated via Step 0.3).
MODULES = [
    {
        "module_id": "M1",
        "module_name": "Propionate oxidation",
        "module_type": "catabolic_flux",
        "used_in_stages": "2,4,8,9,12",
        "rxn_ids": ["R01_M1_propionate_ox"],
        "verified_ecs": ["6.4.1.3", "2.1.3.1", "5.4.99.2", "6.2.1.5", "7.2.4.2", "1.1.1.37", "1.1.1.38", "1.3.5.1"],
        "optional_ecs": [],
        "no_ec_items": ["cytoplasmic fumarate reductase (Stage 2.3/2.4)"],
    },
    {
        "module_id": "M2",
        "module_name": "Butyrate oxidation",
        "module_type": "catabolic_flux",
        "used_in_stages": "2,4,8,9,12",
        "rxn_ids": ["R02_M2_butyrate_ox"],
        "verified_ecs": ["2.8.3.8", "2.3.1.8", "2.7.2.1", "2.3.1.9", "1.3.8.1", "1.3.1.109", "1.5.5.1"],
        "optional_ecs": [],
        "no_ec_items": ["etfA/etfB carrier complex (map to K03522/K03521 in Step 0.5/Stage 2.3)"],
    },
    {
        "module_id": "M3",
        "module_name": "Ethanol and acetate oxidation",
        "module_type": "catabolic_flux",
        "used_in_stages": "2,4,8,9,12",
        "rxn_ids": ["R03_M3_ethanol_ox", "R04_M3_acetate_ox"],
        "verified_ecs": ["1.1.1.1", "1.2.7.5", "1.2.1.3", "1.2.1.10", "1.2.7.4", "2.3.1.169", "4.2.1.1", "2.3.1.8", "2.7.2.1"],
        "optional_ecs": ["3.5.4.25", "2.5.1.9"],
        "no_ec_items": [],
    },
    {
        "module_id": "M4",
        "module_name": "Hydrogenotrophic methanogenesis",
        "module_type": "catabolic_flux",
        "used_in_stages": "2,4,5,6,8,9,12",
        "rxn_ids": ["R05_M4_hydrogenotrophic_methanogenesis"],
        "verified_ecs": ["1.2.7.12", "2.3.1.101", "3.5.4.27", "1.5.98.1", "1.5.98.2", "2.8.4.1", "7.2.1.4", "1.8.98.1"],
        "optional_ecs": [],
        "no_ec_items": [],
    },
    {
        "module_id": "M5",
        "module_name": "Acetoclastic methanogenesis",
        "module_type": "catabolic_flux",
        "used_in_stages": "2,4,5,6,8,9,12",
        "rxn_ids": ["R06_M5_acetoclastic_methanogenesis"],
        "verified_ecs": ["2.7.2.1", "2.3.1.8", "6.2.1.1", "1.2.7.4", "2.3.1.169", "2.8.4.1", "7.2.1.4"],
        "optional_ecs": [],
        "no_ec_items": ["generic raw label 'Acetate decarboxylation enzymes' consolidated here"],
    },
    {
        "module_id": "M6a",
        "module_name": "Mediated electron transfer (MIET, formate <-> H2)",
        "module_type": "electron_transfer",
        "used_in_stages": "2,4,8,9,12",
        "rxn_ids": ["R07_M6a_formate_h2_transfer"],
        "verified_ecs": ["1.12.7.2", "1.12.1.3", "1.12.98.1", "1.17.1.10", "1.17.1.9"],
        "optional_ecs": [],
        "no_ec_items": ["formate hydrogenlyase (fdh + hydrogenase)", "Hox", "Ech", "Ehb", "periplasmic FDH", "membrane-bound quinone-linked FDH", "FDH1"],
    },
    {
        "module_id": "M6b",
        "module_name": "Direct electron transfer (DIET)",
        "module_type": "electron_transfer",
        "used_in_stages": "2,4,5,8,9,10,12",
        "rxn_ids": ["R08_M6b_DIET_donor_half", "R09_M6b_DIET_acceptor_half", "R10_M6b_DIET_net"],
        "verified_ecs": ["7.2.1.2", "7.1.1.8", "7.1.1.2", "1.18.1.3"],
        "optional_ecs": [],
        "no_ec_items": ["c-type cytochromes (CxxCH)", "cytochrome b:quinone oxidoreductase", "iron-sulfur oxidoreductase", "PilA/e-pili & outer-surface cytochromes (added in Stage 2.4)"],
    },
    {
        "module_id": "M7",
        "module_name": "Quorum-sensing signalling",
        "module_type": "regulatory_non_flux",
        "used_in_stages": "2,3,4,12",
        "rxn_ids": ["R11_M7_quorum_sensing"],
        "verified_ecs": ["2.3.1.184"],
        "optional_ecs": [],
        "no_ec_items": ["LuxR-type receptors & signal-degrading enzymes (added in Stage 3.6)"],
    },
]

EXCLUDED_MISLABELED_ECS = {
    "1.2.99.6": "Confirmed by both KEGG and MetaCyc 30.1 to be aldehyde/carboxylate reductase (0 KOs in KEGG), not formate hydrogenlyase.",
}


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ANALYSIS_DIR.mkdir(parents=True, exist_ok=True)

    # Load Step 0.2 balanced reactions
    with STEP02_TSV.open(encoding="utf-8") as fh:
        rxn_map = {r["rxn_id"]: r for r in csv.DictReader(fh, delimiter="\t")}

    # Load Step 0.3 verified current ECs -> KOs
    with STEP03_TSV.open(encoding="utf-8") as fh:
        ec_rows = list(csv.DictReader(fh, delimiter="\t"))

    ec_to_kos: dict[str, set[str]] = {}
    all_current_verified_ecs: set[str] = set()
    for r in ec_rows:
        for cec in r["current_ec"].split(";"):
            cec = cec.strip()
            if not cec:
                continue
            all_current_verified_ecs.add(cec)
            ec_to_kos.setdefault(cec, set())
            for ko in r["ko_ids"].split(";"):
                if ko.strip():
                    ec_to_kos[cec].add(ko.strip())

    # Validate module registry invariants
    mod_ids = [m["module_id"] for m in MODULES]
    assert len(mod_ids) == len(set(mod_ids)) == 8, "Module IDs must be unique and count == 8 (M1-M7 with M6a/M6b)"

    mapped_rxns: list[str] = []
    assigned_ecs: set[str] = set()
    ec_to_mods: dict[str, list[str]] = {}

    out_rows: list[dict] = []
    for m in MODULES:
        eqs = []
        statuses = []
        for rid in m["rxn_ids"]:
            if rid not in rxn_map:
                raise KeyError(f"Reaction {rid} missing from Step 0.2 TSV")
            mapped_rxns.append(rid)
            eqs.append(rxn_map[rid]["equation"])
            statuses.append(rxn_map[rid]["balance_status"])

        all_mod_ecs = m["verified_ecs"] + m["optional_ecs"]
        mod_kos: set[str] = set()
        for ec in all_mod_ecs:
            if ec not in all_current_verified_ecs:
                raise ValueError(f"EC {ec} in {m['module_id']} was not found as a verified current EC in Step 0.3!")
            assigned_ecs.add(ec)
            ec_to_mods.setdefault(ec, []).append(m["module_id"])
            mod_kos.update(ec_to_kos.get(ec, set()))

        out_rows.append({
            "module_id": m["module_id"],
            "module_name": m["module_name"],
            "module_type": m["module_type"],
            "used_in_stages": m["used_in_stages"],
            "rxn_ids": ";".join(m["rxn_ids"]),
            "balanced_equations": " | ".join(eqs),
            "balance_statuses": ";".join(statuses),
            "verified_current_ecs": ";".join(m["verified_ecs"]),
            "optional_ecs": ";".join(m["optional_ecs"]) if m["optional_ecs"] else "none",
            "kegg_ko_pool_from_ecs": ";".join(sorted(mod_kos)) if mod_kos else "none",
            "ko_pool_count": len(mod_kos),
            "no_ec_items_for_later_steps": "; ".join(m["no_ec_items"]) if m["no_ec_items"] else "none",
        })

    # Coverage audits
    unmapped_rxns = sorted(set(rxn_map.keys()) - set(mapped_rxns))
    dup_rxns = [r for r in mapped_rxns if mapped_rxns.count(r) > 1]
    unassigned_ecs = sorted(all_current_verified_ecs - assigned_ecs - set(EXCLUDED_MISLABELED_ECS.keys()))
    shared_ecs = {ec: mods for ec, mods in sorted(ec_to_mods.items()) if len(mods) > 1}

    # Write TSV
    tsv_path = OUT_DIR / "step04_locked_modules.tsv"
    fieldnames = list(out_rows[0].keys())
    with tsv_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)

    # Write Markdown
    md = [
        "# Stage 0 — Step 0.4: Locked Module Registry (M1–M7)",
        "",
        "Fixed, immutable module IDs reused across **Stages 2, 4, 8, 9, 10, and 12** (combining Step 0.2 balanced equations and Step 0.3 KEGG + MetaCyc 30.1 verified current ECs/KOs).",
        "",
        "> **Scope note:** This is Step 0.4 only. Exact required/alternative marker sets `R_m` (`AND`/`OR` logic) are finalized in **Step 0.5**; the verbatim membership rule header is added in **Step 0.6**; transfer-mode lock is recorded in **Step 0.7**.",
        "",
        "| Module ID | Name | Type | Reactions | Balanced equation(s) | Verified current ECs | Optional ECs | Non-EC items (later steps) |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for r in out_rows:
        md.append(
            f"| **`{r['module_id']}`** | {r['module_name']} | {r['module_type']} | `{r['rxn_ids']}` | "
            f"`{r['balanced_equations']}` | `{r['verified_current_ecs']}` | `{r['optional_ecs']}` | "
            f"{r['no_ec_items_for_later_steps']} |"
        )

    md += [
        "",
        "## Excluded Mislabeled EC",
        "",
    ]
    for ec, reason in EXCLUDED_MISLABELED_ECS.items():
        md.append(f"- **`{ec}`** — {reason}")

    md += [
        "",
        "## Shared Enzymes Across Multiple Modules",
        "",
        "Expected under the many-to-many design (e.g., acetate activation and Wood–Ljungdahl / methanogenesis enzymes appear in more than one module):",
        "",
    ]
    for ec, mods in shared_ecs.items():
        md.append(f"- **`{ec}`** → {', '.join(mods)}")
    md.append("")
    (OUT_DIR / "step04_locked_modules.md").write_text("\n".join(md), encoding="utf-8")

    # Audit log
    ok = (len(unmapped_rxns) == 0 and len(dup_rxns) == 0 and len(unassigned_ecs) == 0)
    audit = [
        "Stage 0 — Step 0.4 Module Lock Audit",
        "====================================",
        f"Locked module IDs ({len(mod_ids)}): {', '.join(mod_ids)}",
        f"Step 0.2 reactions mapped: {len(mapped_rxns)}/{len(rxn_map)} (unmapped={unmapped_rxns}, duplicates={dup_rxns})",
        f"Step 0.3 verified current ECs assigned: {len(assigned_ecs)} (excluded={list(EXCLUDED_MISLABELED_ECS.keys())}, unassigned={unassigned_ecs})",
        f"Shared ECs across modules ({len(shared_ecs)}): {shared_ecs}",
        "",
        f"OVERALL STATUS: {'PASS' if ok else 'FAIL'}",
        "",
    ]
    (ANALYSIS_DIR / "step04_module_lock_audit.txt").write_text("\n".join(audit), encoding="utf-8")
    print("\n".join(audit))
    if not ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
