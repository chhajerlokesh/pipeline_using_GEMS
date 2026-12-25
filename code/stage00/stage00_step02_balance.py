#!/usr/bin/env python3
"""
Stage 0 — Step 0.2: Balanced Reaction Equations & Atom/Charge Verification

Writes every reaction from Step 0.1 (substrate -> acetate + H2/formate or e-
-> CH4 + CO2/HCO3-) as a stoichiometrically balanced equation and verifies
C, H, O, and charge conservation on both sides.

DIET (M6b) is written with separate donor and acceptor half-reactions plus the
net reaction (2 * donor + 1 * acceptor). Also verifies cancellation of e- and
checks coupled Buswell CH4 yields against PDF Table (page 22).

Scope: Step 0.2 ONLY (does NOT run Step 0.3 EC/KO lookup, Step 0.4 final module
locking, Step 0.5 marker sets, or Step 0.6 membership rule).
Uses Python standard library only.
"""

from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "stages" / "00_modules" / "output"
ANALYSIS_DIR = ROOT / "stages" / "00_modules" / "analysis"

# Chemical species composition: (C, H, O, charge)
SPECIES: dict[str, tuple[int, int, int, int]] = {
    "CH3CH2COO-": (3, 5, 2, -1),    # propionate
    "CH3CH2CH2COO-": (4, 7, 2, -1), # butyrate
    "CH3CH2OH": (2, 6, 1, 0),       # ethanol
    "CH3COO-": (2, 3, 2, -1),       # acetate
    "HCO3-": (1, 1, 3, -1),         # bicarbonate
    "HCOO-": (1, 1, 2, -1),         # formate
    "H2O": (0, 2, 1, 0),            # water
    "H+": (0, 1, 0, +1),            # proton
    "H2": (0, 2, 0, 0),             # dihydrogen
    "CH4": (1, 4, 0, 0),            # methane
    "e-": (0, 0, 0, -1),            # electron (half-reactions only)
}

# Each reaction: stoichiometric dict (negative = reactant, positive = product)
# Units: dimensionless mol per mol of reaction.
# delta_g0_prime_kj_mol: textbook standard values from PDF Stage 0 table
# (to be recomputed at reactor conditions in Stage 8 using eQuilibrator).
REACTIONS: list[dict] = [
    {
        "rxn_id": "R01_M1_propionate_ox",
        "module_ref": "M1",
        "reaction_type": "flux",
        "process": "Propionate oxidation",
        "equation_display": "CH3CH2COO- + 3 H2O -> CH3COO- + HCO3- + H+ + 3 H2",
        "stoich": {
            "CH3CH2COO-": -1,
            "H2O": -3,
            "CH3COO-": +1,
            "HCO3-": +1,
            "H+": +1,
            "H2": +3,
        },
        "dg0_prime_kj_mol": "+76.1",
        "source_note": "Enzyme list §1; PDF Stage 0 table (p. 4)",
    },
    {
        "rxn_id": "R02_M2_butyrate_ox",
        "module_ref": "M2",
        "reaction_type": "flux",
        "process": "Butyrate oxidation",
        "equation_display": "CH3CH2CH2COO- + 2 H2O -> 2 CH3COO- + H+ + 2 H2",
        "stoich": {
            "CH3CH2CH2COO-": -1,
            "H2O": -2,
            "CH3COO-": +2,
            "H+": +1,
            "H2": +2,
        },
        "dg0_prime_kj_mol": "+48.3",
        "source_note": "Enzyme list §2; PDF Stage 0 table (p. 4)",
    },
    {
        "rxn_id": "R03_M3_ethanol_ox",
        "module_ref": "M3",
        "reaction_type": "flux",
        "process": "Ethanol oxidation",
        "equation_display": "CH3CH2OH + H2O -> CH3COO- + H+ + 2 H2",
        "stoich": {
            "CH3CH2OH": -1,
            "H2O": -1,
            "CH3COO-": +1,
            "H+": +1,
            "H2": +2,
        },
        "dg0_prime_kj_mol": "+9.6",
        "source_note": "Enzyme list §3; PDF Stage 0 table (p. 4)",
    },
    {
        "rxn_id": "R04_M3_acetate_ox",
        "module_ref": "M3",
        "reaction_type": "flux",
        "process": "Syntrophic acetate oxidation (SAO)",
        "equation_display": "CH3COO- + 4 H2O -> 2 HCO3- + H+ + 4 H2",
        "stoich": {
            "CH3COO-": -1,
            "H2O": -4,
            "HCO3-": +2,
            "H+": +1,
            "H2": +4,
        },
        "dg0_prime_kj_mol": "+104.6",
        "source_note": "Enzyme list §3; PDF Stage 0 table (p. 4)",
    },
    {
        "rxn_id": "R05_M4_hydrogenotrophic_methanogenesis",
        "module_ref": "M4",
        "reaction_type": "flux",
        "process": "Hydrogenotrophic methanogenesis",
        "equation_display": "4 H2 + HCO3- + H+ -> CH4 + 3 H2O",
        "stoich": {
            "H2": -4,
            "HCO3-": -1,
            "H+": -1,
            "CH4": +1,
            "H2O": +3,
        },
        "dg0_prime_kj_mol": "-135.6",
        "source_note": "Enzyme list §6; PDF Stage 0 table (p. 4)",
    },
    {
        "rxn_id": "R06_M5_acetoclastic_methanogenesis",
        "module_ref": "M5",
        "reaction_type": "flux",
        "process": "Acetoclastic methanogenesis",
        "equation_display": "CH3COO- + H2O -> CH4 + HCO3-",
        "stoich": {
            "CH3COO-": -1,
            "H2O": -1,
            "CH4": +1,
            "HCO3-": +1,
        },
        "dg0_prime_kj_mol": "-31.0",
        "source_note": "PDF Stage 0 table (p. 4); enzymes split across §3 and §6 in Enzyme list.txt",
    },
    {
        "rxn_id": "R07_M6a_formate_h2_transfer",
        "module_ref": "M6a",
        "reaction_type": "flux",
        "process": "Mediated transfer (formate <-> H2)",
        "equation_display": "HCOO- + H2O -> HCO3- + H2",
        "stoich": {
            "HCOO-": -1,
            "H2O": -1,
            "HCO3-": +1,
            "H2": +1,
        },
        "dg0_prime_kj_mol": "+1.3",
        "source_note": "Enzyme list §4; PDF Stage 0 table (p. 4)",
    },
    {
        "rxn_id": "R08_M6b_DIET_donor_half",
        "module_ref": "M6b",
        "reaction_type": "half_reaction_donor",
        "process": "DIET donor half-reaction (ethanol -> acetate + e-)",
        "equation_display": "CH3CH2OH + H2O -> CH3COO- + 5 H+ + 4 e-",
        "stoich": {
            "CH3CH2OH": -1,
            "H2O": -1,
            "CH3COO-": +1,
            "H+": +5,
            "e-": +4,
        },
        "dg0_prime_kj_mol": "n/a (half-reaction; Stage 8)",
        "source_note": "Enzyme list §5; PDF Stage 0 table (p. 5)",
    },
    {
        "rxn_id": "R09_M6b_DIET_acceptor_half",
        "module_ref": "M6b",
        "reaction_type": "half_reaction_acceptor",
        "process": "DIET acceptor half-reaction (HCO3- + e- -> CH4)",
        "equation_display": "HCO3- + 9 H+ + 8 e- -> CH4 + 3 H2O",
        "stoich": {
            "HCO3-": -1,
            "H+": -9,
            "e-": -8,
            "CH4": +1,
            "H2O": +3,
        },
        "dg0_prime_kj_mol": "n/a (half-reaction; Stage 8)",
        "source_note": "Enzyme list §5; PDF Stage 0 table (p. 5)",
    },
    {
        "rxn_id": "R10_M6b_DIET_net",
        "module_ref": "M6b",
        "reaction_type": "net_coupled",
        "process": "DIET net reaction (2 x donor + 1 x acceptor)",
        "equation_display": "2 CH3CH2OH + HCO3- -> 2 CH3COO- + H+ + CH4 + H2O",
        "stoich": {
            "CH3CH2OH": -2,
            "HCO3-": -1,
            "CH3COO-": +2,
            "H+": +1,
            "CH4": +1,
            "H2O": +1,
        },
        "dg0_prime_kj_mol": "n/a (Stage 8 eQuilibrator)",
        "source_note": "Derived as 2 x R08 + 1 x R09; PDF Stage 0 table (p. 5)",
    },
    {
        "rxn_id": "R11_M7_quorum_sensing",
        "module_ref": "M7",
        "reaction_type": "regulatory_non_flux",
        "process": "Quorum-sensing signalling (AHL synthesis)",
        "equation_display": "n/a (regulatory, not a stoichiometric flux reaction)",
        "stoich": {},
        "dg0_prime_kj_mol": "n/a",
        "source_note": "Workbook rows 29-30; PDF Stage 0 table (p. 5)",
    },
]


def compute_balance(stoich: dict[str, int]) -> dict[str, int]:
    lhs = [0, 0, 0, 0]  # C, H, O, charge
    rhs = [0, 0, 0, 0]
    for sp, coeff in stoich.items():
        if sp not in SPECIES:
            raise KeyError(f"Unknown species: {sp}")
        comp = SPECIES[sp]
        if coeff < 0:
            for i in range(4):
                lhs[i] += (-coeff) * comp[i]
        elif coeff > 0:
            for i in range(4):
                rhs[i] += coeff * comp[i]
    return {
        "lhs_C": lhs[0], "rhs_C": rhs[0], "delta_C": rhs[0] - lhs[0],
        "lhs_H": lhs[1], "rhs_H": rhs[1], "delta_H": rhs[1] - lhs[1],
        "lhs_O": lhs[2], "rhs_O": rhs[2], "delta_O": rhs[2] - lhs[2],
        "lhs_q": lhs[3], "rhs_q": rhs[3], "delta_q": rhs[3] - lhs[3],
    }


def combine_stoich(weighted: list[tuple[float, dict[str, int]]]) -> dict[str, float]:
    net: dict[str, float] = {}
    for w, st in weighted:
        for sp, coeff in st.items():
            net[sp] = net.get(sp, 0.0) + w * coeff
    return {sp: round(v, 9) for sp, v in net.items() if abs(v) > 1e-9}


def format_stoich_dict(stoich: dict[str, int]) -> str:
    if not stoich:
        return "n/a"
    return ";".join(f"{k}:{v:+d}" for k, v in stoich.items())


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ANALYSIS_DIR.mkdir(parents=True, exist_ok=True)

    tsv_rows: list[dict] = []
    all_pass = True

    for rxn in REACTIONS:
        if not rxn["stoich"]:
            status = "NON_FLUX_NA"
            bal = {k: "n/a" for k in (
                "lhs_C", "rhs_C", "delta_C",
                "lhs_H", "rhs_H", "delta_H",
                "lhs_O", "rhs_O", "delta_O",
                "lhs_q", "rhs_q", "delta_q",
            )}
        else:
            bal = compute_balance(rxn["stoich"])
            ok = (
                bal["delta_C"] == 0
                and bal["delta_H"] == 0
                and bal["delta_O"] == 0
                and bal["delta_q"] == 0
            )
            status = "BALANCED" if ok else "IMBALANCED"
            if not ok:
                all_pass = False

        tsv_rows.append({
            "rxn_id": rxn["rxn_id"],
            "module_ref": rxn["module_ref"],
            "reaction_type": rxn["reaction_type"],
            "process": rxn["process"],
            "equation": rxn["equation_display"],
            "stoichiometry_mol_per_mol": format_stoich_dict(rxn["stoich"]),
            "lhs_C": bal["lhs_C"], "rhs_C": bal["rhs_C"], "delta_C": bal["delta_C"],
            "lhs_H": bal["lhs_H"], "rhs_H": bal["rhs_H"], "delta_H": bal["delta_H"],
            "lhs_O": bal["lhs_O"], "rhs_O": bal["rhs_O"], "delta_O": bal["delta_O"],
            "lhs_charge": bal["lhs_q"], "rhs_charge": bal["rhs_q"], "delta_charge": bal["delta_q"],
            "balance_status": status,
            "dg0_prime_kj_mol_textbook": rxn["dg0_prime_kj_mol"],
            "source_note": rxn["source_note"],
        })

    # Verify DIET half-reaction sum: 2 * R08 + 1 * R09 == R10
    by_id = {r["rxn_id"]: r["stoich"] for r in REACTIONS}
    diet_sum = combine_stoich([
        (2, by_id["R08_M6b_DIET_donor_half"]),
        (1, by_id["R09_M6b_DIET_acceptor_half"]),
    ])
    diet_net_match = (diet_sum == {k: float(v) for k, v in by_id["R10_M6b_DIET_net"].items()})
    if not diet_net_match:
        all_pass = False

    # Verify MIET equivalence: 2 * R03 (ethanol) + 1 * R05 (H2 methanogenesis) == R10 (DIET net)
    miet_equiv = combine_stoich([
        (2, by_id["R03_M3_ethanol_ox"]),
        (1, by_id["R05_M4_hydrogenotrophic_methanogenesis"]),
    ])
    miet_diet_equiv = (miet_equiv == {k: float(v) for k, v in by_id["R10_M6b_DIET_net"].items()})
    if not miet_diet_equiv:
        all_pass = False

    # Verify coupled Buswell CH4 yields (mol CH4 per mol substrate; PDF p. 22)
    buswell_checks = [
        ("Propionate (R01 + 0.75*R05 + 1*R06)", [(1, "R01_M1_propionate_ox"), (0.75, "R05_M4_hydrogenotrophic_methanogenesis"), (1, "R06_M5_acetoclastic_methanogenesis")], 1.75),
        ("Butyrate (R02 + 0.5*R05 + 2*R06)", [(1, "R02_M2_butyrate_ox"), (0.5, "R05_M4_hydrogenotrophic_methanogenesis"), (2, "R06_M5_acetoclastic_methanogenesis")], 2.50),
        ("Ethanol (R03 + 0.5*R05 + 1*R06)", [(1, "R03_M3_ethanol_ox"), (0.5, "R05_M4_hydrogenotrophic_methanogenesis"), (1, "R06_M5_acetoclastic_methanogenesis")], 1.50),
        ("Acetate via M5 (R06)", [(1, "R06_M5_acetoclastic_methanogenesis")], 1.00),
        ("Acetate via SAO+M4 (R04 + 1*R05)", [(1, "R04_M3_acetate_ox"), (1, "R05_M4_hydrogenotrophic_methanogenesis")], 1.00),
    ]
    buswell_results: list[tuple[str, float, float, bool]] = []
    for label, terms, expected_ch4 in buswell_checks:
        combined = combine_stoich([(w, by_id[rid]) for w, rid in terms])
        actual_ch4 = combined.get("CH4", 0.0)
        h2_left = abs(combined.get("H2", 0.0)) < 1e-9
        ace_left = label.startswith("Acetate") or abs(combined.get("CH3COO-", 0.0)) < 1e-9
        ok = abs(actual_ch4 - expected_ch4) < 1e-9 and h2_left and ace_left
        buswell_results.append((label, actual_ch4, expected_ch4, ok))
        if not ok:
            all_pass = False

    # Write TSV
    tsv_path = OUT_DIR / "step02_balanced_reactions.tsv"
    fieldnames = list(tsv_rows[0].keys())
    with tsv_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(tsv_rows)

    # Write Markdown summary
    md_lines = [
        "# Stage 0 — Step 0.2: Balanced Reaction Equations",
        "",
        "All stoichiometric reactions from Step 0.1 written as balanced equations (mol per mol; dimensionless coefficients), verified for **C, H, O, and charge** conservation on both sides.",
        "",
        "> **Scope note:** This is Step 0.2 only. EC/KO verification (Step 0.3), final module locking (Step 0.4), marker sets `R_m` (Step 0.5), and the verbatim membership rule header (Step 0.6) follow in subsequent steps. `ΔG°′` values are textbook standard values from the Stage 0 table and will be recomputed at reactor conditions in Stage 8 (eQuilibrator).",
        "",
        "## Balanced Equations Table",
        "",
        "| ID | Mod. | Process | Balanced equation | C (L/R) | H (L/R) | O (L/R) | Charge (L/R) | Status | Textbook ΔG°′ (kJ/mol) |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in tsv_rows:
        c_str = f"{r['lhs_C']}/{r['rhs_C']}" if r["lhs_C"] != "n/a" else "n/a"
        h_str = f"{r['lhs_H']}/{r['rhs_H']}" if r["lhs_H"] != "n/a" else "n/a"
        o_str = f"{r['lhs_O']}/{r['rhs_O']}" if r["lhs_O"] != "n/a" else "n/a"
        q_str = f"{r['lhs_charge']}/{r['rhs_charge']}" if r["lhs_charge"] != "n/a" else "n/a"
        md_lines.append(
            f"| `{r['rxn_id']}` | {r['module_ref']} | {r['process']} | `{r['equation']}` | "
            f"{c_str} | {h_str} | {o_str} | {q_str} | {r['balance_status']} | {r['dg0_prime_kj_mol_textbook']} |"
        )

    md_lines += [
        "",
        "## DIET Half-Reaction & Coupling Checks",
        "",
        f"- **2 × Donor (`R08`) + 1 × Acceptor (`R09`) == Net (`R10`):** `{'PASS' if diet_net_match else 'FAIL'}` (electrons cancel: `+8 e-` from donor + `-8 e-` to acceptor = `0`).",
        f"- **MIET equivalence (`2 × R03 + 1 × R05 == R10`):** `{'PASS' if miet_diet_equiv else 'FAIL'}` (same net conversion of ethanol + HCO₃⁻ to acetate + CH₄).",
        "",
        "## Coupled Buswell CH4 Yield Cross-Checks (vs. PDF p. 22)",
        "",
        "| Pathway | Calculated CH4 (mol/mol substrate) | Expected Buswell yield | Status |",
        "|---|---|---|---|",
    ]
    for label, actual, expected, ok in buswell_results:
        md_lines.append(f"| {label} | {actual:.2f} | {expected:.2f} | {'PASS' if ok else 'FAIL'} |")

    md_lines += [
        "",
        f"**Overall Step 0.2 check:** `{'PASS' if all_pass else 'FAIL'}`",
        "",
    ]
    (OUT_DIR / "step02_balanced_reactions.md").write_text("\n".join(md_lines), encoding="utf-8")

    # Write analysis audit log
    audit_lines = [
        "Stage 0 — Step 0.2 Balance Verification Audit",
        "=============================================",
        f"Total entries checked: {len(tsv_rows)} (10 stoichiometric reactions/half-reactions + 1 regulatory non-flux M7)",
    ]
    for r in tsv_rows:
        audit_lines.append(
            f"  {r['rxn_id']}: {r['balance_status']} "
            f"(dC={r['delta_C']}, dH={r['delta_H']}, dO={r['delta_O']}, dq={r['delta_charge']})"
        )
    audit_lines += [
        "",
        f"DIET electron-cancellation check (2*R08 + R09 == R10): {'PASS' if diet_net_match else 'FAIL'}",
        f"MIET vs DIET net equivalence (2*R03 + R05 == R10):     {'PASS' if miet_diet_equiv else 'FAIL'}",
        "",
        "Buswell CH4 yield cross-checks:",
    ]
    for label, actual, expected, ok in buswell_results:
        audit_lines.append(f"  - {label}: {actual:.2f} vs {expected:.2f} -> {'PASS' if ok else 'FAIL'}")
    audit_lines += [
        "",
        f"OVERALL STATUS: {'PASS' if all_pass else 'FAIL'}",
        "",
    ]
    (ANALYSIS_DIR / "step02_balance_audit.txt").write_text("\n".join(audit_lines), encoding="utf-8")
    print("\n".join(audit_lines))

    if not all_pass:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
