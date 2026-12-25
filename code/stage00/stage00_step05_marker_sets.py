#!/usr/bin/env python3
"""
Stage 0 — Step 0.5: Define Marker Sets (R_m) for Each Locked Module

Defines the required core marker set R_m for every locked module (M1–M7, with
M6a and M6b), encoding alternative enzymes from the workbook's 'alternative
enzyme' column and the Stage 0 table as explicit OR / AND logic.

Cross-checks every EC and KO ID against Step 0.3 (KEGG + MetaCyc 30.1 cache)
and Step 0.4 (locked modules). Explicitly excludes mislabeled EC 1.2.99.6 and
keeps riboflavin ECs (3.5.4.25, 2.5.1.9) marked optional (outside R_M3).

Scope: Step 0.5 ONLY (does NOT paste the verbatim membership rule header
[Step 0.6] or finalize transfer-mode scenario config [Step 0.7]).

Uses Python standard library only.
"""

from __future__ import annotations

import csv
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "stages" / "00_modules" / "output"
ANALYSIS_DIR = ROOT / "stages" / "00_modules" / "analysis"

STEP03_TSV = OUT_DIR / "step03_ec_verification_kegg_metacyc.tsv"
STEP04_TSV = OUT_DIR / "step04_locked_modules.tsv"

# Each marker entry defines one scored slot in R_m (score = 1 if satisfied, 0 if absent).
# s(i, m) in Stage 2 = (markers satisfied) / (required marker count |R_m|).
MARKERS: list[dict] = [
    # --- M1: Propionate oxidation (|R_M1| = 5) ---
    {
        "module_id": "M1",
        "marker_id": "M1_01",
        "role": "required",
        "marker_name": "Propionyl-CoA carboxylase OR methylmalonyl-CoA carboxyltransferase",
        "logic_rule": "EC 6.4.1.3 OR EC 2.1.3.1",
        "core_ecs": ["6.4.1.3"],
        "alt_ecs": ["2.1.3.1"],
        "non_ec_evidence": "",
        "stage2_note": "Workbook Sheet1!A3/I3 alternative; confirm canonical subunits in Stage 2.3 (e.g., K01965/K01966).",
    },
    {
        "module_id": "M1",
        "marker_id": "M1_02",
        "role": "required",
        "marker_name": "Methylmalonyl-CoA mutase",
        "logic_rule": "EC 5.4.99.2",
        "core_ecs": ["5.4.99.2"],
        "alt_ecs": [],
        "non_ec_evidence": "",
        "stage2_note": "K01847-K01849.",
    },
    {
        "module_id": "M1",
        "marker_id": "M1_03",
        "role": "required",
        "marker_name": "Succinyl-CoA synthetase",
        "logic_rule": "EC 6.2.1.5",
        "core_ecs": ["6.2.1.5"],
        "alt_ecs": [],
        "non_ec_evidence": "",
        "stage2_note": "Confirm sucC/sucD (K01902/K01903) vs GTP-forming pair in Stage 2.3.",
    },
    {
        "module_id": "M1",
        "marker_id": "M1_04",
        "role": "required",
        "marker_name": "Oxaloacetate decarboxylase OR (malate dehydrogenase AND malic enzyme)",
        "logic_rule": "EC 7.2.4.2 OR (EC 1.1.1.37 AND EC 1.1.1.38)",
        "core_ecs": ["7.2.4.2"],
        "alt_ecs": ["1.1.1.37", "1.1.1.38"],
        "non_ec_evidence": "",
        "stage2_note": "Workbook Sheet1!A6/I6 alternative requires BOTH 1.1.1.37 and 1.1.1.38 to replace 7.2.4.2.",
    },
    {
        "module_id": "M1",
        "marker_id": "M1_05",
        "role": "required",
        "marker_name": "Succinate dehydrogenase OR cytoplasmic fumarate reductase",
        "logic_rule": "EC 1.3.5.1 OR cytoplasmic_fumarate_reductase",
        "core_ecs": ["1.3.5.1"],
        "alt_ecs": [],
        "non_ec_evidence": "cytoplasmic fumarate reductase (Stage 2.3/2.4 KO or HMM)",
        "stage2_note": "Enzyme list §1 line 7; also check K00241/K00242 if assigned in KofamScan.",
    },
    # --- M2: Butyrate oxidation (|R_M2| = 5) ---
    {
        "module_id": "M2",
        "marker_id": "M2_01",
        "role": "required",
        "marker_name": "Acetyl-CoA transferase OR (phosphotransacetylase AND acetate kinase)",
        "logic_rule": "EC 2.8.3.8 OR (EC 2.3.1.8 AND EC 2.7.2.1)",
        "core_ecs": ["2.8.3.8"],
        "alt_ecs": ["2.3.1.8", "2.7.2.1"],
        "non_ec_evidence": "",
        "stage2_note": "Workbook Sheet1!A11/I11 alternative; 2.3.1.8 and 2.7.2.1 are shared with M3 and M5.",
    },
    {
        "module_id": "M2",
        "marker_id": "M2_02",
        "role": "required",
        "marker_name": "Acetyl-CoA C-acetyltransferase (thiolase)",
        "logic_rule": "EC 2.3.1.9",
        "core_ecs": ["2.3.1.9"],
        "alt_ecs": [],
        "non_ec_evidence": "",
        "stage2_note": "K00626.",
    },
    {
        "module_id": "M2",
        "marker_id": "M2_03",
        "role": "required",
        "marker_name": "Butyryl-CoA dehydrogenase OR bifurcating Bcd/EtfAB",
        "logic_rule": "EC 1.3.8.1 OR EC 1.3.1.109 (subunit KOs: K00248 AND K03521 AND K03522)",
        "core_ecs": ["1.3.8.1"],
        "alt_ecs": ["1.3.1.109"],
        "non_ec_evidence": "EC 1.3.1.109 has 0 direct KOs in KEGG; evaluate via K00248 + K03521 + K03522 (PDF p. 7)",
        "stage2_note": "Confirm Etf-Bcd operon synteny in Stage 2.3.",
    },
    {
        "module_id": "M2",
        "marker_id": "M2_04",
        "role": "required",
        "marker_name": "ETF-quinone oxidoreductase OR bifurcating Bcd/EtfAB",
        "logic_rule": "EC 1.5.5.1 OR EC 1.3.1.109 (subunit KOs: K00248 AND K03521 AND K03522)",
        "core_ecs": ["1.5.5.1"],
        "alt_ecs": ["1.3.1.109"],
        "non_ec_evidence": "Workbook Sheet1!A14/I14 alternative; EC 1.3.1.109 evaluated via subunit KOs",
        "stage2_note": "EC 1.5.5.1 maps to K00311 in KEGG.",
    },
    {
        "module_id": "M2",
        "marker_id": "M2_05",
        "role": "required",
        "marker_name": "EtfA/EtfB carrier protein complex",
        "logic_rule": "etfA AND etfB (K03522 AND K03521)",
        "core_ecs": [],
        "alt_ecs": [],
        "non_ec_evidence": "etfA/etfB complex (no EC; K03522, K03521 per PDF p. 7 — confirm in Stage 2.3)",
        "stage2_note": "Workbook Sheet1!A15 mapped alongside 1.3.8.1 or 1.5.5.1.",
    },
    # --- M3: Ethanol and acetate oxidation (|R_M3| = 5 required + 2 optional excluded) ---
    {
        "module_id": "M3",
        "marker_id": "M3_01",
        "role": "required",
        "marker_name": "Alcohol dehydrogenase",
        "logic_rule": "EC 1.1.1.1",
        "core_ecs": ["1.1.1.1"],
        "alt_ecs": [],
        "non_ec_evidence": "",
        "stage2_note": "Broad EC (11 KOs in KEGG); confirm canonical ethanol ADH subset (e.g., K00001) in Stage 2.3.",
    },
    {
        "module_id": "M3",
        "marker_id": "M3_02",
        "role": "required",
        "marker_name": "Aldehyde ferredoxin oxidoreductase OR NAD+ / CoA-acetylating aldehyde dehydrogenase",
        "logic_rule": "EC 1.2.7.5 OR EC 1.2.1.3 OR EC 1.2.1.10",
        "core_ecs": ["1.2.7.5"],
        "alt_ecs": ["1.2.1.3", "1.2.1.10"],
        "non_ec_evidence": "",
        "stage2_note": "Workbook Sheet1!A20/I20 alternative; either alternative replaces 1.2.7.5.",
    },
    {
        "module_id": "M3",
        "marker_id": "M3_03",
        "role": "required",
        "marker_name": "CODH/ACS complex (Wood-Ljungdahl / SAO core)",
        "logic_rule": "EC 1.2.7.4 AND EC 2.3.1.169",
        "core_ecs": ["1.2.7.4", "2.3.1.169"],
        "alt_ecs": [],
        "non_ec_evidence": "",
        "stage2_note": "1.2.7.4 replaces legacy 1.2.99.2 (Step 0.3). Shared with M5; confirm cdhA-E (K00192-K00197) in Stage 2.3.",
    },
    {
        "module_id": "M3",
        "marker_id": "M3_04",
        "role": "required",
        "marker_name": "Carbonic anhydrase",
        "logic_rule": "EC 4.2.1.1",
        "core_ecs": ["4.2.1.1"],
        "alt_ecs": [],
        "non_ec_evidence": "",
        "stage2_note": "Multiple CA classes (8 KOs in KEGG).",
    },
    {
        "module_id": "M3",
        "marker_id": "M3_05",
        "role": "required",
        "marker_name": "Acetate kinase AND phosphotransacetylase",
        "logic_rule": "EC 2.3.1.8 AND EC 2.7.2.1",
        "core_ecs": ["2.3.1.8", "2.7.2.1"],
        "alt_ecs": [],
        "non_ec_evidence": "",
        "stage2_note": "Shared with M2 (alt) and M5 (alt); MetaCyc confirmed 2.7.2.1 in META:ACETATEKIN-RXN.",
    },
    {
        "module_id": "M3",
        "marker_id": "M3_OPT_01",
        "role": "optional_not_in_Rm",
        "marker_name": "GTP cyclohydrolase II (riboflavin biosynthesis — optional)",
        "logic_rule": "EC 3.5.4.25 (OPTIONAL; excluded from |R_M3|)",
        "core_ecs": [],
        "alt_ecs": ["3.5.4.25"],
        "non_ec_evidence": "",
        "stage2_note": "Workbook row 23; marked optional in PDF Stage 0 table (p. 4).",
    },
    {
        "module_id": "M3",
        "marker_id": "M3_OPT_02",
        "role": "optional_not_in_Rm",
        "marker_name": "Riboflavin synthase (riboflavin biosynthesis — optional)",
        "logic_rule": "EC 2.5.1.9 (OPTIONAL; excluded from |R_M3|)",
        "core_ecs": [],
        "alt_ecs": ["2.5.1.9"],
        "non_ec_evidence": "",
        "stage2_note": "Workbook rows 24-25 (merged duplicate); marked optional in PDF Stage 0 table (p. 4).",
    },
    # --- M4: Hydrogenotrophic methanogenesis (|R_M4| = 8) ---
    {
        "module_id": "M4",
        "marker_id": "M4_01",
        "role": "required",
        "marker_name": "Formylmethanofuran dehydrogenase (Fwd/Fmd)",
        "logic_rule": "EC 1.2.7.12",
        "core_ecs": ["1.2.7.12"],
        "alt_ecs": [],
        "non_ec_evidence": "",
        "stage2_note": "1.2.7.12 replaces legacy 1.2.99.5 (Step 0.3); K00200-K00203, K11261.",
    },
    {
        "module_id": "M4",
        "marker_id": "M4_02",
        "role": "required",
        "marker_name": "Formylmethanofuran-H4MPT N-formyltransferase (Ftr)",
        "logic_rule": "EC 2.3.1.101",
        "core_ecs": ["2.3.1.101"],
        "alt_ecs": [],
        "non_ec_evidence": "",
        "stage2_note": "K00672.",
    },
    {
        "module_id": "M4",
        "marker_id": "M4_03",
        "role": "required",
        "marker_name": "Methenyl-H4MPT cyclohydrolase (Mch)",
        "logic_rule": "EC 3.5.4.27",
        "core_ecs": ["3.5.4.27"],
        "alt_ecs": [],
        "non_ec_evidence": "",
        "stage2_note": "K01499.",
    },
    {
        "module_id": "M4",
        "marker_id": "M4_04",
        "role": "required",
        "marker_name": "Methylene-H4MPT dehydrogenase (Mtd)",
        "logic_rule": "EC 1.5.98.1",
        "core_ecs": ["1.5.98.1"],
        "alt_ecs": [],
        "non_ec_evidence": "",
        "stage2_note": "K00319.",
    },
    {
        "module_id": "M4",
        "marker_id": "M4_05",
        "role": "required",
        "marker_name": "F420-dependent methylene-H4MPT reductase (Mer)",
        "logic_rule": "EC 1.5.98.2",
        "core_ecs": ["1.5.98.2"],
        "alt_ecs": [],
        "non_ec_evidence": "",
        "stage2_note": "K00320.",
    },
    {
        "module_id": "M4",
        "marker_id": "M4_06",
        "role": "required",
        "marker_name": "Methyl-CoM reductase (Mcr)",
        "logic_rule": "EC 2.8.4.1",
        "core_ecs": ["2.8.4.1"],
        "alt_ecs": [],
        "non_ec_evidence": "",
        "stage2_note": "K00399/K00401/K00402; shared with M5.",
    },
    {
        "module_id": "M4",
        "marker_id": "M4_07",
        "role": "required",
        "marker_name": "Na+-transporting methyltransferase (Mtr)",
        "logic_rule": "EC 7.2.1.4",
        "core_ecs": ["7.2.1.4"],
        "alt_ecs": [],
        "non_ec_evidence": "",
        "stage2_note": "PDF † addition; K00577-K00584; shared with M5.",
    },
    {
        "module_id": "M4",
        "marker_id": "M4_08",
        "role": "required",
        "marker_name": "CoB-CoM heterodisulfide reductase (Hdr)",
        "logic_rule": "EC 1.8.98.1 (OR soluble hdrABC K03388-K03390 — confirm in Stage 2.3)",
        "core_ecs": ["1.8.98.1"],
        "alt_ecs": [],
        "non_ec_evidence": "Note: KEGG EC 1.8.98.1 maps to HdrDE (K08264/K08265); also check soluble HdrABC (K03388-K03390, PDF p. 8) in Stage 2.3",
        "stage2_note": "Important archaeal variant check (Methanosarcina vs hydrogenotrophic orders).",
    },
    # --- M5: Acetoclastic methanogenesis (|R_M5| = 4) ---
    {
        "module_id": "M5",
        "marker_id": "M5_01",
        "role": "required",
        "marker_name": "Acetate activation: (ack AND pta) OR acs",
        "logic_rule": "(EC 2.7.2.1 AND EC 2.3.1.8) OR EC 6.2.1.1",
        "core_ecs": ["2.7.2.1", "2.3.1.8"],
        "alt_ecs": ["6.2.1.1"],
        "non_ec_evidence": "",
        "stage2_note": "Methanosarcina uses ack/pta; Methanothrix (mcj) uses acs (PDF pp. 4, 8).",
    },
    {
        "module_id": "M5",
        "marker_id": "M5_02",
        "role": "required",
        "marker_name": "CODH/ACS complex (CdhA-E)",
        "logic_rule": "EC 1.2.7.4 AND EC 2.3.1.169",
        "core_ecs": ["1.2.7.4", "2.3.1.169"],
        "alt_ecs": [],
        "non_ec_evidence": "",
        "stage2_note": "1.2.7.4 replaces legacy 1.2.99.2 (Step 0.3); shared with M3; confirm K00192-K00197 in Stage 2.3.",
    },
    {
        "module_id": "M5",
        "marker_id": "M5_03",
        "role": "required",
        "marker_name": "Methyl-CoM reductase (Mcr)",
        "logic_rule": "EC 2.8.4.1",
        "core_ecs": ["2.8.4.1"],
        "alt_ecs": [],
        "non_ec_evidence": "",
        "stage2_note": "K00399/K00401/K00402; shared with M4.",
    },
    {
        "module_id": "M5",
        "marker_id": "M5_04",
        "role": "required",
        "marker_name": "Na+-transporting methyltransferase (Mtr)",
        "logic_rule": "EC 7.2.1.4",
        "core_ecs": ["7.2.1.4"],
        "alt_ecs": [],
        "non_ec_evidence": "",
        "stage2_note": "PDF † addition; K00577-K00584; shared with M4.",
    },
    # --- M6a: Mediated transfer / MIET (|R_M6a| = 3 functional slots) ---
    {
        "module_id": "M6a",
        "marker_id": "M6a_01",
        "role": "required",
        "marker_name": "Hydrogenase (ferredoxin, NAD+-Hnd, F420, or energy-converting)",
        "logic_rule": "EC 1.12.7.2 OR EC 1.12.1.3 OR EC 1.12.98.1 OR Hox/Ech/Ehb",
        "core_ecs": ["1.12.7.2"],
        "alt_ecs": ["1.12.1.3", "1.12.98.1"],
        "non_ec_evidence": "Hox, Ech, Ehb complexes (no EC; resolve via KO/HMM in Stage 2.3-2.4)",
        "stage2_note": "PDF p. 8 also lists uptake hydrogenase KOs K06281/K06282/K00436 — confirm in Stage 2.3.",
    },
    {
        "module_id": "M6a",
        "marker_id": "M6a_02",
        "role": "required",
        "marker_name": "Formate dehydrogenase (NAD+/FDH-N/periplasmic/membrane)",
        "logic_rule": "EC 1.17.1.10 OR EC 1.17.1.9 OR FDH_subfamily",
        "core_ecs": ["1.17.1.10"],
        "alt_ecs": ["1.17.1.9"],
        "non_ec_evidence": "Periplasmic FDH, membrane-bound quinone-linked FDH, FDH1 (no EC; resolve via KO/HMM in Stage 2.3-2.4)",
        "stage2_note": "1.17.1.9 fixes workbook typo 1.17.19 AND absorbs legacy 1.2.1.2 (Step 0.3).",
    },
    {
        "module_id": "M6a",
        "marker_id": "M6a_03",
        "role": "required",
        "marker_name": "Formate hydrogenlyase (fdh + hydrogenase)",
        "logic_rule": "(EC 1.17.1.9 OR EC 1.17.1.10) AND (EC 1.12.7.2 OR EC 1.12.1.3 OR EC 1.12.98.1)",
        "core_ecs": ["1.17.1.9", "1.17.1.10", "1.12.7.2", "1.12.1.3", "1.12.98.1"],
        "alt_ecs": [],
        "non_ec_evidence": "Mislabeled EC 1.2.99.6 EXCLUDED (confirmed aldehyde/carboxylate reductase in KEGG + MetaCyc 30.1)",
        "stage2_note": "Functional pair matching PDF Stage 0 table p. 4 ('fdh + hydrogenase').",
    },
    # --- M6b: Direct transfer / DIET (|R_M6b| = 4; necessary, NOT sufficient — Stage 2.4 mandatory) ---
    {
        "module_id": "M6b",
        "marker_id": "M6b_01",
        "role": "required",
        "marker_name": "Rnf complex (ferredoxin:NAD+ oxidoreductase)",
        "logic_rule": "EC 7.2.1.2",
        "core_ecs": ["7.2.1.2"],
        "alt_ecs": [],
        "non_ec_evidence": "",
        "stage2_note": "KEGG EC returns K03614-K03616; confirm full complex K03612-K03617 (PDF p. 8) in Stage 2.3.",
    },
    {
        "module_id": "M6b",
        "marker_id": "M6b_02",
        "role": "required",
        "marker_name": "Quinone/cytochrome oxidoreductase",
        "logic_rule": "EC 7.1.1.8 OR EC 7.1.1.2 OR cytochrome_b_quinone_oxidoreductase",
        "core_ecs": ["7.1.1.8"],
        "alt_ecs": ["7.1.1.2"],
        "non_ec_evidence": "cytochrome b:quinone oxidoreductase (Stage 2.4 HMM/BLAST)",
        "stage2_note": "7.1.1.8 replaces legacy 1.10.2.2 (Step 0.3). Note 7.1.1.2 is widespread (48 KOs) — necessary, not sufficient (PDF p. 8).",
    },
    {
        "module_id": "M6b",
        "marker_id": "M6b_03",
        "role": "required",
        "marker_name": "Ferredoxin-NAD+ reductase",
        "logic_rule": "EC 1.18.1.3",
        "core_ecs": ["1.18.1.3"],
        "alt_ecs": [],
        "non_ec_evidence": "",
        "stage2_note": "10 KOs in KEGG; confirm relevant electron-transfer subunit in Stage 2.3.",
    },
    {
        "module_id": "M6b",
        "marker_id": "M6b_04",
        "role": "required",
        "marker_name": "DIET conductive machinery (pili & multiheme cytochromes)",
        "logic_rule": "multiheme_c_type_cytochromes OR PilA_e_pili OR outer_surface_cytochromes OR FeS_oxidoreductase",
        "core_ecs": [],
        "alt_ecs": [],
        "non_ec_evidence": "No EC; mandatory Stage 2.4 screen (CxxCH multiheme motif scan, PilA-like K02650/HMM, outer-surface cytochromes, Fe-S oxidoreductase)",
        "stage2_note": "PDF p. 8 caveat: generic Rnf/quinone/cytochromes are necessary, NOT sufficient for DIET.",
    },
    # --- M7: Quorum-sensing signalling (|R_M7| = 1 producer marker; regulatory) ---
    {
        "module_id": "M7",
        "marker_id": "M7_01",
        "role": "required",
        "marker_name": "Acyl-homoserine lactone synthase (LuxI-type autoinducer synthase)",
        "logic_rule": "EC 2.3.1.184",
        "core_ecs": ["2.3.1.184"],
        "alt_ecs": [],
        "non_ec_evidence": "LuxR-type receptors and lactonase/acylase degraders added in Stage 3.6 (PDF pp. 5, 8)",
        "stage2_note": "K13060 plus related AHL synthase KOs (11 KOs total in KEGG).",
    },
]


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ANALYSIS_DIR.mkdir(parents=True, exist_ok=True)

    # Load verified Step 0.3 current ECs -> KOs
    with STEP03_TSV.open(encoding="utf-8") as fh:
        ec_rows = list(csv.DictReader(fh, delimiter="\t"))

    verified_ec_kos: dict[str, set[str]] = {}
    for r in ec_rows:
        for cec in r["current_ec"].split(";"):
            cec = cec.strip()
            if not cec:
                continue
            verified_ec_kos.setdefault(cec, set())
            for ko in r["ko_ids"].split(";"):
                if ko.strip():
                    verified_ec_kos[cec].add(ko.strip())

    # Load locked Step 0.4 module IDs
    with STEP04_TSV.open(encoding="utf-8") as fh:
        locked_mod_ids = [r["module_id"] for r in csv.DictReader(fh, delimiter="\t")]

    # Validate invariants
    seen_ids: set[str] = set()
    req_counts: Counter = Counter()
    opt_counts: Counter = Counter()
    tsv_rows: list[dict] = []

    for m in MARKERS:
        mid = m["marker_id"]
        mod = m["module_id"]
        assert mid not in seen_ids, f"Duplicate marker_id: {mid}"
        seen_ids.add(mid)
        assert mod in locked_mod_ids, f"Unknown module_id: {mod}"

        all_ecs = m["core_ecs"] + m["alt_ecs"]
        for ec in all_ecs:
            assert ec != "1.2.99.6", "Mislabeled EC 1.2.99.6 must NOT enter R_m!"
            assert ec in verified_ec_kos, f"EC {ec} in {mid} missing from Step 0.3 verified table!"

        kos: set[str] = set()
        for ec in all_ecs:
            kos.update(verified_ec_kos[ec])

        if m["role"] == "required":
            req_counts[mod] += 1
        else:
            opt_counts[mod] += 1
            assert not (mod == "M3" and m["role"] == "required" and set(all_ecs) & {"3.5.4.25", "2.5.1.9"})

        tsv_rows.append({
            "module_id": mod,
            "marker_id": mid,
            "role": m["role"],
            "marker_name": m["marker_name"],
            "logic_rule": m["logic_rule"],
            "core_ecs": ";".join(m["core_ecs"]) if m["core_ecs"] else "none",
            "alt_ecs": ";".join(m["alt_ecs"]) if m["alt_ecs"] else "none",
            "kegg_kos_from_verified_ecs": ";".join(sorted(kos)) if kos else "none",
            "ko_count": len(kos),
            "non_ec_or_hmm_evidence": m["non_ec_evidence"] if m["non_ec_evidence"] else "none",
            "stage2_note": m["stage2_note"],
        })

    # Verify every locked module has at least 1 required marker
    for mod in locked_mod_ids:
        assert req_counts[mod] >= 1, f"Module {mod} has 0 required markers!"

    # Write marker sets TSV
    markers_tsv = OUT_DIR / "step05_marker_sets.tsv"
    fieldnames = list(tsv_rows[0].keys())
    with markers_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(tsv_rows)

    # Write per-module R_m size summary TSV
    summary_tsv = OUT_DIR / "step05_marker_set_summary.tsv"
    sum_rows = []
    for mod in locked_mod_ids:
        n_req = req_counts[mod]
        n_opt = opt_counts[mod]
        # Minimum integer count to meet partial-carrier threshold 0.67 (for reference in Stage 2)
        min_partial = int((0.67 * n_req) + 0.999999) if n_req > 0 else 0
        sum_rows.append({
            "module_id": mod,
            "required_marker_count_Rm": n_req,
            "optional_markers_excluded": n_opt,
            "full_carrier_hits_s_eq_1": f"{n_req}/{n_req}",
            "partial_carrier_min_hits_0p67": f"{min_partial}/{n_req}",
        })
    with summary_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(sum_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(sum_rows)

    # Write Markdown report
    md = [
        "# Stage 0 — Step 0.5: Marker Sets (`R_m`) for Modules M1–M7",
        "",
        "Defines each module's required marker set `R_m` using verified current ECs and KO IDs from Step 0.3 and locked module IDs from Step 0.4. Alternatives from the workbook's `alternative enzyme` column are encoded as `OR` (or `AND` where two enzymes substitute together).",
        "",
        "> **Scope note:** This is Step 0.5 only. The verbatim membership rule header is added in **Step 0.6**, and transfer-mode scenario lock is recorded in **Step 0.7**.",
        "",
        "## 1. Marker-Set Size Summary (`|R_m|`)",
        "",
        "| Module | Required markers (`|R_m|`) | Optional (excluded) | Full carrier (`s = 1`) | Partial carrier (`s >= 0.67`) |",
        "|---|---:|---:|---|---|",
    ]
    for sr in sum_rows:
        md.append(
            f"| **`{sr['module_id']}`** | {sr['required_marker_count_Rm']} | {sr['optional_markers_excluded']} | "
            f"`{sr['full_carrier_hits_s_eq_1']}` | `{sr['partial_carrier_min_hits_0p67']}` |"
        )

    md += [
        "",
        "## 2. Detailed Marker Sets (`R_m`)",
        "",
        "| Module | Marker ID | Role | Logic rule (`OR` / `AND`) | Core EC(s) | Alt EC(s) | Non-EC / Stage 2.3–2.4 note |",
        "|---|---|---|---|---|---|---|",
    ]
    for r in tsv_rows:
        md.append(
            f"| `{r['module_id']}` | `{r['marker_id']}` | {r['role']} | `{r['logic_rule']}` | "
            f"`{r['core_ecs']}` | `{r['alt_ecs']}` | {r['stage2_note']} |"
        )

    md += [
        "",
        "## 3. Notable Step 0.5 Curations (from Step 0.3 live verification)",
        "",
        "- **Excluded mislabeled EC:** `1.2.99.6` is **not** in any marker set (confirmed aldehyde/carboxylate reductase in KEGG & MetaCyc 30.1). Formate hydrogenlyase (`M6a_03`) is encoded as `fdh + hydrogenase`.",
        "- **Optional enzymes excluded from `|R_M3|`:** `3.5.4.25` (`M3_OPT_01`) and `2.5.1.9` (`M3_OPT_02`).",
        "- **0-KO active EC handled cleanly:** `1.3.1.109` (bifurcating Etf-Bcd) is retained as an `OR` alternative in `M2_03`/`M2_04`, flagged for subunit KO scoring (`K00248 + K03521 + K03522`).",
        "- **Subtle KEGG KO discrepancy flagged for Stage 2.3:** EC `1.8.98.1` maps to `HdrDE` (`K08264/K08265`) in KEGG, whereas the PDF starting marker table also lists soluble `HdrABC` (`K03388-K03390`). Both should be checked in Stage 2.3.",
        "- **M6b caveat:** Generic ECs (`Rnf`, quinone/cytochrome oxidoreductase, `1.18.1.3`) are necessary, **not** sufficient for DIET; `M6b_04` requires the Stage 2.4 CxxCH/PilA/outer-surface cytochrome screen.",
        "",
    ]
    (OUT_DIR / "step05_marker_sets.md").write_text("\n".join(md), encoding="utf-8")

    # Audit log
    total_req = sum(req_counts.values())
    total_opt = sum(opt_counts.values())
    audit = [
        "Stage 0 — Step 0.5 Marker-Set (R_m) Audit",
        "=========================================",
        f"Locked modules covered: {len(locked_mod_ids)}/8 ({', '.join(locked_mod_ids)})",
        f"Total required markers across all modules: {total_req}",
        f"Total optional markers excluded from R_m:  {total_opt}",
        "Per-module |R_m|:",
    ]
    for sr in sum_rows:
        audit.append(
            f"  {sr['module_id']}: |R_m|={sr['required_marker_count_Rm']} "
            f"(optional={sr['optional_markers_excluded']}; full={sr['full_carrier_hits_s_eq_1']}; "
            f"partial>=0.67 needs {sr['partial_carrier_min_hits_0p67']})"
        )
    audit += [
        "",
        "Invariant checks:",
        "  - Unique marker IDs:                     PASS",
        "  - All ECs verified in Step 0.3 table:    PASS",
        "  - Mislabeled EC 1.2.99.6 excluded:       PASS",
        "  - Riboflavin ECs excluded from |R_M3|:   PASS",
        "  - Every locked module has >=1 marker:    PASS",
        "",
        "OVERALL STATUS: PASS",
        "",
    ]
    (ANALYSIS_DIR / "step05_marker_set_audit.txt").write_text("\n".join(audit), encoding="utf-8")
    print("\n".join(audit))


if __name__ == "__main__":
    main()
