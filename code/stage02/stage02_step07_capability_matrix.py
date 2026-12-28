#!/usr/bin/env python3
"""
Stage 2 — Step 2.7: Strain x Module Capability Matrix (With Real Locus Tags)

Scores all 27 strains against ALL 35 required markers fixed in Stage 0 Step 0.5
(M1=5, M2=5, M3=5, M4=8, M5=4, M6a=3, M6b=4, M7=1) using:
  - Step 2.2 per-strain gene -> KO mapper tables (50,468 KEGG pairs; real locus tags)
  - Step 2.3 confirmed KO dictionary (incl. HdrABC K03388-K03390, EtfAB K03521/K03522,
    Cdh K00192-K00197, Frd/Sdh K00239-K00242, Rnf K03612-K03617, uptake Hyd K06281/K06282/K00436)
  - Step 2.4 sequence & PGAP annotation screens (for non-EC DIET/MIET markers)

Strict rule enforcement (exits non-zero on ANY violation):
  - Every satisfied marker carries real locus tag(s); every missing marker carries
    an explicit 'absent (...)' string explaining what was searched.
  - All AND/OR alternative rules from Stage 0 Step 0.5 are evaluated explicitly.
  - Mislabeled EC 1.2.99.6 is NEVER counted.
  - Optional riboflavin ECs (3.5.4.25, 2.5.1.9) are NEVER counted inside |R_M3|.
  - All 27 x 8 = 216 (strain, module) cells are populated.

Uses Python standard library only.
"""

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
S0_MARKERS = ROOT / "stages" / "00_modules" / "output" / "step05_marker_sets.tsv"
S0_EC_VER = ROOT / "stages" / "00_modules" / "output" / "step03_ec_verification_kegg_metacyc.tsv"
S1_MASTER = ROOT / "stages" / "01_genomes" / "output" / "step07_master_genome_inventory.tsv"
S2_MAPPER_DIR = ROOT / "stages" / "02_capability" / "output" / "step02_ko_assignment"
S2_KO_SUM = ROOT / "stages" / "02_capability" / "output" / "step02_ko_summary.tsv"
S2_ET_HITS = ROOT / "stages" / "02_capability" / "output" / "step04_et_screens" / "electron_transfer_screen_all_hits.tsv"
S2_CYT = ROOT / "stages" / "02_capability" / "output" / "step04_et_screens" / "multiheme_cxxch_candidates.tsv"
S2_PILA = ROOT / "stages" / "02_capability" / "output" / "step04_et_screens" / "pila_aromatic_candidates.tsv"
S2_DMND = ROOT / "stages" / "02_capability" / "output" / "step04_et_screens" / "diamond_et_and_marker_hits.tsv"
OUT_DIR = ROOT / "stages" / "02_capability" / "output"
ANALYSIS_DIR = ROOT / "stages" / "02_capability" / "analysis"

MODULES_ORDER = ["M1", "M2", "M3", "M4", "M5", "M6a", "M6b", "M7"]


def load_ec_to_kos(path: Path) -> dict[str, set[str]]:
    mp: dict[str, set[str]] = defaultdict(set)
    with path.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            for cec in r["current_ec"].split(";"):
                cec = cec.strip()
                if not cec or cec == "1.2.99.6":
                    continue
                for ko in r["ko_ids"].split(";"):
                    if ko.strip():
                        mp[cec].add(ko.strip())
    return mp


def load_strain_kos(mapper_path: Path) -> dict[str, list[str]]:
    ko_to_loci: dict[str, list[str]] = defaultdict(list)
    with mapper_path.open(encoding="utf-8") as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) == 2:
                locus, ko = parts[0], parts[1]
                if locus not in ko_to_loci[ko]:
                    ko_to_loci[ko].append(locus)
    return ko_to_loci


def hits_for_kos(ko_to_loci: dict[str, list[str]], kos: set[str]) -> list[str]:
    loci: list[str] = []
    for ko in sorted(kos):
        for lt in ko_to_loci.get(ko, []):
            loci.append(f"{lt}({ko})")
    return list(dict.fromkeys(loci))


def format_loci(loci: list[str], max_show: int = 4) -> str:
    if not loci:
        return ""
    if len(loci) <= max_show:
        return ",".join(loci)
    return ",".join(loci[:max_show]) + f"(+{len(loci)-max_show}more)"


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ANALYSIS_DIR.mkdir(parents=True, exist_ok=True)

    ec_kos = load_ec_to_kos(S0_EC_VER)

    with S1_MASTER.open(encoding="utf-8") as fh:
        master_rows = list(csv.DictReader(fh, delimiter="\t"))

    with S2_KO_SUM.open(encoding="utf-8") as fh:
        ko_sum_map = {r["strain_code"]: r for r in csv.DictReader(fh, delimiter="\t")}

    # Load Step 2.4 ET screen hits per strain -> feature -> [locus(score)]
    et_hits: dict[str, dict[str, list[str]]] = defaultdict(lambda: defaultdict(list))
    with S2_ET_HITS.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            et_hits[r["strain_code"]][r["feature"]].append(f"{r['locus_tag']}({r['feature']})")

    # Load strict CxxCH >= 5 multiheme hits per strain (for M6b_04 high-confidence tag)
    cyt_ge5: dict[str, list[str]] = defaultdict(list)
    with S2_CYT.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if int(r["cxxch_count"]) >= 5:
                cyt_ge5[r["strain_code"]].append(f"{r['locus_tag']}(CxxCH={r['cxxch_count']})")

    # Load PilA aromatic candidates per strain
    pila_cands: dict[str, list[str]] = defaultdict(list)
    with S2_PILA.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            pila_cands[r["strain_code"]].append(f"{r['locus_tag']}(PilA,{r['aromatic_pct']}%)")

    # Load verified DIAMOND BLASTp hits (Step 2.4 deep pass)
    # 1) M1_01 strict rescue: reviewed EC 2.1.3.1 (Q8GBW6/Q70AC7), pident>=45, scov>=90,
    #    AND PGAP product literally names 'methylmalonyl-CoA carboxyltransferase'
    dmnd_m1_01: dict[str, list[str]] = defaultdict(list)
    dmnd_diet_hi: dict[str, list[str]] = defaultdict(list)
    dmnd_m1_01_cand: dict[str, list[str]] = defaultdict(list)
    if S2_DMND.exists():
        with S2_DMND.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                sc = r["strain_code"]
                pident = float(r["pident"])
                scov = float(r["scovhsp"])
                if r["panel_label"] == "MmcT_2.1.3.1_pfr" and r["ref_uniprot"] == "Q8GBW6":
                    if pident >= 45.0 and scov >= 90.0:
                        if "methylmalonyl-coa carboxyltransferase" in r["pgap_product"].lower():
                            dmnd_m1_01[sc].append(f"{r['locus_tag']}(DMND:2.1.3.1,{pident:.1f}%)")
                        else:
                            dmnd_m1_01_cand[sc].append(f"{r['locus_tag']}({r['pgap_product'][:28]},{pident:.1f}%)")
                    elif pident >= 34.0 and scov >= 85.0 and "propionyl-coa carboxylase" in r["pgap_product"].lower():
                        dmnd_m1_01_cand[sc].append(f"{r['locus_tag']}(pcc_cand,{pident:.1f}%)")
                # Exclude MtrA_mba (methanogen tetrahydromethanopterin S-methyltransferase subunit A, NOT Shewanella MtrA cytochrome!)
                if r["panel_group"] in {"DIET_CYT", "DIET_PILA"} and r["panel_label"] != "MtrA_mba" and pident >= 35.0 and scov >= 60.0:
                    tag = f"{r['locus_tag']}({r['ref_gene']},{pident:.0f}%)"
                    if tag not in dmnd_diet_hi[sc]:
                        dmnd_diet_hi[sc].append(tag)

    # Sanity check: ensure excluded/optional ECs are NOT scored
    def ec(e: str) -> set[str]:
        assert e not in {"1.2.99.6", "3.5.4.25", "2.5.1.9"}, f"Forbidden EC in scoring: {e}"
        return ec_kos[e]

    # Exact marker evaluator functions returning (is_hit: bool, evidence_str: str, branch: str)
    def eval_markers(code: str, k2l: dict[str, list[str]]) -> list[dict]:
        res: list[dict] = []

        def add(mod: str, mid: str, name: str, hit: bool, loci: list[str], branch: str, searched: str) -> None:
            if hit:
                assert loci, f"Hit without locus tag: {code} {mid}"
                ev = format_loci(loci)
            else:
                ev = f"absent ({searched})"
            res.append({
                "strain_code": code,
                "module_id": mod,
                "marker_id": mid,
                "marker_name": name,
                "present": 1 if hit else 0,
                "branch_satisfied": branch if hit else "absent",
                "locus_tags": ";".join(loci) if hit else ev,
                "display_evidence": ev,
            })

        def any_ko(kos: set[str]) -> list[str]:
            return hits_for_kos(k2l, kos)

        # --- M1: Propionate oxidation (|R_M1| = 5; includes Stage 0 Addendum v1.1 OR rules!) ---
        h_core = any_ko(ec("6.4.1.3"))
        h_alt = any_ko(ec("2.1.3.1"))
        h_mmd = any_ko({"K01604"})  # Addendum v1.1: EC 7.2.4.3 (S)-methylmalonyl-CoA decarboxylase (Na+-transporting)
        h_dmnd = dmnd_m1_01.get(code, [])
        if h_core:
            add("M1", "M1_01", "6.4.1.3 OR 2.1.3.1 OR 7.2.4.3", True, h_core, "core:6.4.1.3", "KO 6.4.1.3/2.1.3.1/7.2.4.3")
        elif h_alt:
            add("M1", "M1_01", "6.4.1.3 OR 2.1.3.1 OR 7.2.4.3", True, h_alt, "alt:2.1.3.1", "KO 6.4.1.3/2.1.3.1/7.2.4.3")
        elif h_mmd:
            add("M1", "M1_01", "6.4.1.3 OR 2.1.3.1 OR 7.2.4.3", True, h_mmd, "addendum_v1.1:7.2.4.3(K01604)", "KO 6.4.1.3/2.1.3.1/7.2.4.3")
        elif h_dmnd:
            add("M1", "M1_01", "6.4.1.3 OR 2.1.3.1 OR 7.2.4.3", True, h_dmnd, "alt:2.1.3.1_PGAP+DIAMOND_Q8GBW6", "KO 6.4.1.3/2.1.3.1/7.2.4.3 + DIAMOND")
        else:
            add("M1", "M1_01", "6.4.1.3 OR 2.1.3.1 OR 7.2.4.3", False, [], "", "KO 6.4.1.3/2.1.3.1/K01604 + DIAMOND Q8GBW6/PGAP")

        h = any_ko(ec("5.4.99.2"))
        add("M1", "M1_02", "5.4.99.2", bool(h), h, "core:5.4.99.2", "KO 5.4.99.2")

        h = any_ko(ec("6.2.1.5"))
        add("M1", "M1_03", "6.2.1.5", bool(h), h, "core:6.2.1.5", "KO 6.2.1.5")

        h_core = any_ko(ec("7.2.4.2"))
        h_m1 = any_ko(ec("1.1.1.37"))
        h_m2 = any_ko(ec("1.1.1.38"))
        h_m2_nadp = any_ko({"K00029"})  # Addendum v1.1: EC 1.1.1.40 NADP-malic enzyme (R00216)
        if h_core:
            add("M1", "M1_04", "7.2.4.2 OR (1.1.1.37 AND (1.1.1.38 OR 1.1.1.40))", True, h_core, "core:7.2.4.2", "")
        elif h_m1 and h_m2:
            add("M1", "M1_04", "7.2.4.2 OR (1.1.1.37 AND (1.1.1.38 OR 1.1.1.40))", True, h_m1[:2] + h_m2[:2], "alt:1.1.1.37+1.1.1.38", "")
        elif h_m1 and h_m2_nadp:
            add("M1", "M1_04", "7.2.4.2 OR (1.1.1.37 AND (1.1.1.38 OR 1.1.1.40))", True, h_m1[:2] + h_m2_nadp[:2], "addendum_v1.1:1.1.1.37+1.1.1.40(K00029)", "")
        else:
            add("M1", "M1_04", "7.2.4.2 OR (1.1.1.37 AND (1.1.1.38 OR 1.1.1.40))", False, [], "", "KO 7.2.4.2 or 1.1.1.37+(1.1.1.38/K00029)")

        h = any_ko(ec("1.3.5.1") | {"K00241", "K00242"})
        add("M1", "M1_05", "1.3.5.1 OR frd", bool(h), h, "core:1.3.5.1/sdh-frd", "KO 1.3.5.1/K00241-K00242")

        # --- M2: Butyrate oxidation (|R_M2| = 5) ---
        h_core = any_ko(ec("2.8.3.8"))
        h_pta = any_ko(ec("2.3.1.8"))
        h_ack = any_ko(ec("2.7.2.1"))
        if h_core:
            add("M2", "M2_01", "2.8.3.8 OR (2.3.1.8 AND 2.7.2.1)", True, h_core, "core:2.8.3.8", "")
        elif h_pta and h_ack:
            add("M2", "M2_01", "2.8.3.8 OR (2.3.1.8 AND 2.7.2.1)", True, h_pta[:2] + h_ack[:2], "alt:2.3.1.8+2.7.2.1", "")
        else:
            add("M2", "M2_01", "2.8.3.8 OR (2.3.1.8 AND 2.7.2.1)", False, [], "", "KO 2.8.3.8 or 2.3.1.8+2.7.2.1")

        h = any_ko(ec("2.3.1.9"))
        add("M2", "M2_02", "2.3.1.9", bool(h), h, "core:2.3.1.9", "KO 2.3.1.9")

        h_bcd = any_ko(ec("1.3.8.1"))
        h_etfb = any_ko({"K03521"})
        h_etfa = any_ko({"K03522"})
        if h_bcd and h_etfb and h_etfa:
            add("M2", "M2_03", "1.3.8.1 OR 1.3.1.109(bcd+etfAB)", True, h_bcd[:2] + h_etfa[:1] + h_etfb[:1], "both:1.3.8.1+1.3.1.109", "")
        elif h_bcd:
            add("M2", "M2_03", "1.3.8.1 OR 1.3.1.109(bcd+etfAB)", True, h_bcd, "core:1.3.8.1", "")
        else:
            add("M2", "M2_03", "1.3.8.1 OR 1.3.1.109(bcd+etfAB)", False, [], "", "KO 1.3.8.1/K00248+K03521+K03522")

        h_etfdh = any_ko(ec("1.5.5.1"))
        if h_etfdh:
            add("M2", "M2_04", "1.5.5.1 OR 1.3.1.109(bcd+etfAB)", True, h_etfdh, "core:1.5.5.1", "")
        elif h_bcd and h_etfb and h_etfa:
            add("M2", "M2_04", "1.5.5.1 OR 1.3.1.109(bcd+etfAB)", True, h_bcd[:1] + h_etfa[:1] + h_etfb[:1], "alt:1.3.1.109(bifurc)", "")
        else:
            add("M2", "M2_04", "1.5.5.1 OR 1.3.1.109(bcd+etfAB)", False, [], "", "KO 1.5.5.1 or K00248+K03521+K03522")

        if h_etfa and h_etfb:
            add("M2", "M2_05", "etfA AND etfB (K03522+K03521)", True, h_etfa[:2] + h_etfb[:2], "core:etfAB", "")
        else:
            add("M2", "M2_05", "etfA AND etfB (K03522+K03521)", False, [], "", "KO K03522+K03521")

        # --- M3: Ethanol and acetate oxidation (|R_M3| = 5; riboflavin excluded!) ---
        h = any_ko(ec("1.1.1.1"))
        add("M3", "M3_01", "1.1.1.1", bool(h), h, "core:1.1.1.1", "KO 1.1.1.1")

        h_aor = any_ko(ec("1.2.7.5"))
        h_ald1 = any_ko(ec("1.2.1.3"))
        h_ald2 = any_ko(ec("1.2.1.10"))
        if h_aor:
            add("M3", "M3_02", "1.2.7.5 OR 1.2.1.3 OR 1.2.1.10", True, h_aor, "core:1.2.7.5", "")
        elif h_ald1:
            add("M3", "M3_02", "1.2.7.5 OR 1.2.1.3 OR 1.2.1.10", True, h_ald1, "alt:1.2.1.3", "")
        elif h_ald2:
            add("M3", "M3_02", "1.2.7.5 OR 1.2.1.3 OR 1.2.1.10", True, h_ald2, "alt:1.2.1.10", "")
        else:
            add("M3", "M3_02", "1.2.7.5 OR 1.2.1.3 OR 1.2.1.10", False, [], "", "KO 1.2.7.5/1.2.1.3/1.2.1.10")

        h_codh = any_ko(ec("1.2.7.4"))
        h_acs = any_ko(ec("2.3.1.169"))
        if h_codh and h_acs:
            add("M3", "M3_03", "1.2.7.4 AND 2.3.1.169", True, h_codh[:2] + h_acs[:2], "core:CODH/ACS", "")
        else:
            add("M3", "M3_03", "1.2.7.4 AND 2.3.1.169", False, [], "", "KO 1.2.7.4+2.3.1.169")

        h = any_ko(ec("4.2.1.1"))
        add("M3", "M3_04", "4.2.1.1", bool(h), h, "core:4.2.1.1", "KO 4.2.1.1")

        if h_pta and h_ack:
            add("M3", "M3_05", "2.3.1.8 AND 2.7.2.1", True, h_pta[:2] + h_ack[:2], "core:pta+ack", "")
        else:
            add("M3", "M3_05", "2.3.1.8 AND 2.7.2.1", False, [], "", "KO 2.3.1.8+2.7.2.1")

        # --- M4: Hydrogenotrophic methanogenesis (|R_M4| = 8) ---
        for mid, e_num in [
            ("M4_01", "1.2.7.12"),
            ("M4_02", "2.3.1.101"),
            ("M4_03", "3.5.4.27"),
            ("M4_04", "1.5.98.1"),
            ("M4_05", "1.5.98.2"),
            ("M4_06", "2.8.4.1"),
            ("M4_07", "7.2.1.4"),
        ]:
            h = any_ko(ec(e_num))
            add("M4", mid, e_num, bool(h), h, f"core:{e_num}", f"KO {e_num}")

        h_hdr_de = any_ko(ec("1.8.98.1"))
        h_hdr_abc = any_ko({"K03388", "K03389", "K03390"})
        if h_hdr_de and h_hdr_abc:
            add("M4", "M4_08", "Hdr (1.8.98.1 HdrDE OR HdrABC)", True, h_hdr_de[:2] + h_hdr_abc[:2], "both:HdrDE+HdrABC", "")
        elif h_hdr_de:
            add("M4", "M4_08", "Hdr (1.8.98.1 HdrDE OR HdrABC)", True, h_hdr_de, "core:HdrDE(1.8.98.1)", "")
        elif h_hdr_abc:
            add("M4", "M4_08", "Hdr (1.8.98.1 HdrDE OR HdrABC)", True, h_hdr_abc, "alt:HdrABC(K03388-90)", "")
        else:
            add("M4", "M4_08", "Hdr (1.8.98.1 HdrDE OR HdrABC)", False, [], "", "KO 1.8.98.1 or K03388-K03390")

        # --- M5: Acetoclastic methanogenesis (|R_M5| = 4) ---
        h_acs_m5 = any_ko(ec("6.2.1.1"))
        if h_pta and h_ack:
            add("M5", "M5_01", "(2.7.2.1 AND 2.3.1.8) OR 6.2.1.1", True, h_ack[:2] + h_pta[:2], "core:ack+pta(Methanosarcina-type)", "")
        elif h_acs_m5:
            add("M5", "M5_01", "(2.7.2.1 AND 2.3.1.8) OR 6.2.1.1", True, h_acs_m5, "alt:acs_6.2.1.1(Methanothrix-type)", "")
        else:
            add("M5", "M5_01", "(2.7.2.1 AND 2.3.1.8) OR 6.2.1.1", False, [], "", "KO 2.7.2.1+2.3.1.8 or 6.2.1.1")

        if h_codh and h_acs:
            add("M5", "M5_02", "1.2.7.4 AND 2.3.1.169", True, h_codh[:2] + h_acs[:2], "core:CODH/ACS", "")
        else:
            add("M5", "M5_02", "1.2.7.4 AND 2.3.1.169", False, [], "", "KO 1.2.7.4+2.3.1.169")

        h_mcr = any_ko(ec("2.8.4.1"))
        add("M5", "M5_03", "2.8.4.1", bool(h_mcr), h_mcr, "core:2.8.4.1", "KO 2.8.4.1")

        h_mtr = any_ko(ec("7.2.1.4"))
        add("M5", "M5_04", "7.2.1.4", bool(h_mtr), h_mtr, "core:7.2.1.4", "KO 7.2.1.4")

        # --- M6a: Mediated transfer / MIET (|R_M6a| = 3; NO 1.2.99.6!) ---
        hyd_kos = ec("1.12.7.2") | ec("1.12.1.3") | ec("1.12.98.1") | {"K06281", "K06282", "K00436", "K14110", "K18005"}
        h_hyd = any_ko(hyd_kos) or et_hits[code].get("hydrogenase", [])
        add("M6a", "M6a_01", "Hydrogenase (1.12.* or Hox/Ech/Ehb)", bool(h_hyd), h_hyd, "KO_or_PGAP:hydrogenase", "KO hyd + PGAP Step 2.4")

        fdh_kos = ec("1.17.1.10") | ec("1.17.1.9")
        h_fdh = any_ko(fdh_kos) or et_hits[code].get("formate_dehydrogenase", [])
        add("M6a", "M6a_02", "FDH (1.17.1.10/1.17.1.9 or PGAP FDH)", bool(h_fdh), h_fdh, "KO_or_PGAP:FDH", "KO fdh + PGAP Step 2.4")

        if h_hyd and h_fdh:
            add("M6a", "M6a_03", "FHL (fdh AND hydrogenase; no 1.2.99.6)", True, h_fdh[:2] + h_hyd[:2], "both:fdh+hyd", "")
        else:
            add("M6a", "M6a_03", "FHL (fdh AND hydrogenase; no 1.2.99.6)", False, [], "", "requires both fdh and hydrogenase")

        # --- M6b: Direct transfer / DIET (|R_M6b| = 4; necessary, NOT sufficient) ---
        rnf_kos = ec("7.2.1.2") | {"K03612", "K03613", "K03617"}
        h_rnf = any_ko(rnf_kos) or et_hits[code].get("rnf_complex", [])
        add("M6b", "M6b_01", "Rnf complex (7.2.1.2)", bool(h_rnf), h_rnf, "KO_or_PGAP:Rnf", "KO 7.2.1.2/K03612-17 + Step 2.4")

        h_qox = any_ko(ec("7.1.1.8") | ec("7.1.1.2")) or et_hits[code].get("cytochrome_b_quinone", [])
        add("M6b", "M6b_02", "7.1.1.8 OR 7.1.1.2 OR cyt_b:quinone", bool(h_qox), h_qox, "KO_or_PGAP:quinone_oxred", "KO 7.1.1.8/7.1.1.2 + Step 2.4")

        h_fnr = any_ko(ec("1.18.1.3"))
        add("M6b", "M6b_03", "1.18.1.3 (Fd-NAD+ reductase)", bool(h_fnr), h_fnr, "core:1.18.1.3", "KO 1.18.1.3")

        # M6b_04: require real Step 2.4 multiheme (CxxCH>=5), PilA aromatic candidate, OR DIAMOND DIET cyt/PilA (>=35%, scov>=60%)
        h_diet_mach = cyt_ge5[code] + pila_cands[code] + dmnd_diet_hi.get(code, [])
        add("M6b", "M6b_04", "Multiheme cyt (CxxCH>=5) OR arom. PilA OR DIAMOND DIET", bool(h_diet_mach), h_diet_mach, "Step2.4:CxxCH>=5/PilA/DIAMOND", "Step 2.4 CxxCH>=5 / PilA>=9%arom / DIAMOND")

        # --- M7: Quorum-sensing signalling producer (|R_M7| = 1; regulatory) ---
        h_qs = any_ko(ec("2.3.1.184"))
        add("M7", "M7_01", "2.3.1.184 (LuxI-type AHL synthase)", bool(h_qs), h_qs, "core:2.3.1.184", "KO 2.3.1.184")

        return res

    marker_detail_rows: list[dict] = []
    matrix_rows: list[dict] = []
    cell_long_rows: list[dict] = []
    supp_rows: list[dict] = []

    for mr in master_rows:
        code = mr["strain_code"]
        k2l = load_strain_kos(S2_MAPPER_DIR / f"{code}.mapper.tsv")
        m_hits = eval_markers(code, k2l)
        marker_detail_rows.extend(m_hits)

        # Supplementary PDF pp. 7-8 KOs & DIAMOND diagnostics (kept outside immutable |R_m|)
        supp_rows.append({
            "strain_code": code,
            "M1_01_diamond_2_1_3_1_verified": format_loci(dmnd_m1_01.get(code, []), 3) or "none",
            "M1_01_diamond_candidate_unverified": format_loci(dmnd_m1_01_cand.get(code, []), 3) or "none",
            "M1_04_K00029_1_1_1_40_maeB": format_loci(hits_for_kos(k2l, {"K00029"}), 3) or "none",
            "M2_K01715_crt_crotonase": format_loci(hits_for_kos(k2l, {"K01715"}), 3) or "none",
            "M2_K00074_hbd": format_loci(hits_for_kos(k2l, {"K00074"}), 3) or "none",
            "M6a_K14110_ehbA": format_loci(hits_for_kos(k2l, {"K14110"}), 3) or "none",
            "M6a_K18005_hoxF": format_loci(hits_for_kos(k2l, {"K18005"}), 3) or "none",
            "M6b_K02650_pilA": format_loci(hits_for_kos(k2l, {"K02650"}), 3) or "none",
            "M6b_DIAMOND_DIET_homologs": format_loci(dmnd_diet_hi.get(code, []), 6) or "none",
        })

        by_mod: dict[str, list[dict]] = defaultdict(list)
        for h in m_hits:
            by_mod[h["module_id"]].append(h)

        row_wide = {
            "strain_code": code,
            "canonical_organism_name": mr["canonical_organism_name"],
            "domain": mr["domain"],
            "ko_strain_match": ko_sum_map[code]["strain_match_status"],
        }
        for mod in MODULES_ORDER:
            items = by_mod[mod]
            req = len(items)
            found = sum(x["present"] for x in items)
            score = found / req if req else 0.0
            row_wide[f"{mod}_score"] = f"{found}/{req} ({score:.2f})"
            loci_summary = " | ".join(f"{x['marker_id']}:{x['display_evidence']}" for x in items)
            cell_long_rows.append({
                "strain_code": code,
                "canonical_organism_name": mr["canonical_organism_name"],
                "domain": mr["domain"],
                "ko_strain_match": ko_sum_map[code]["strain_match_status"],
                "module_id": mod,
                "markers_found": found,
                "markers_required": req,
                "score_s": f"{score:.4f}",
                "marker_breakdown_with_locus_tags": loci_summary,
            })
        matrix_rows.append(row_wide)

    # Assert completeness invariant: 27 x 8 = 216 cells
    assert len(matrix_rows) == 27, f"Expected 27 strain rows, got {len(matrix_rows)}"
    assert len(cell_long_rows) == 27 * 8 == 216, f"Expected 216 cells, got {len(cell_long_rows)}"

    # Write marker-level detail TSV (full locus tags behind every single claim!)
    with (OUT_DIR / "step07_marker_hits_detail.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(marker_detail_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(marker_detail_rows)

    # Write long cell table (inputs Step 2.8 cleanly)
    with (OUT_DIR / "step07_capability_matrix_long.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cell_long_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(cell_long_rows)

    # Write supplementary PDF pp. 7-8 KOs & DIAMOND diagnostic table
    with (OUT_DIR / "step07_supplementary_markers.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(supp_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(supp_rows)

    # Write wide matrix TSV & Markdown
    with (OUT_DIR / "step07_capability_matrix.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(matrix_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(matrix_rows)

    md = [
        "# Stage 2 — Step 2.7: Strain × Module Capability Matrix (27 Strains × 8 Modules)",
        "",
        "Cell format: `markers found / markers required (score s)`. Full locus tags (or explicit `'absent (...)'`) for every single cell live in `step07_marker_hits_detail.tsv` and `step07_capability_matrix_long.tsv`.",
        "",
        "> **Provenance note:** Strains marked `*` (`cgt`, `dsy`, `mba`, `mfi`, `mma`, `mmp`) are same-species **different strains** in KEGG `link/ko` vs. local FASTA (see Step 2.2 audit). Scores are **never rounded up**.",
        "",
        "| Code | Name | Domain | `M1` | `M2` | `M3` | `M4` | `M5` | `M6a` | `M6b` | `M7` |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in matrix_rows:
        star = "*" if r["ko_strain_match"] == "SAME_SPECIES_DIFF_STRAIN" else ""
        md.append(
            f"| `{r['strain_code']}{star}` | *{r['canonical_organism_name']}* | `{r['domain'].replace('d__', '')}` | "
            + " | ".join(f"`{r[f'{m}_score']}`" for m in MODULES_ORDER)
            + " |"
        )
    md.append("")
    (OUT_DIR / "step07_capability_matrix.md").write_text("\n".join(md), encoding="utf-8")

    # Audit log
    audit = [
        "Stage 2 — Step 2.7 Capability Matrix Audit",
        "==========================================",
        f"Strains scored:                  {len(matrix_rows)}/27",
        f"Module cells populated (27x8):   {len(cell_long_rows)}/216",
        f"Total (strain x marker) rows:    {len(marker_detail_rows)} (27 x 35 = 945)",
        f"Markers with real locus tags:    {sum(1 for x in marker_detail_rows if x['present']==1)}",
        f"Markers explicitly 'absent':     {sum(1 for x in marker_detail_rows if x['present']==0)}",
        "",
        "Rule enforcement checks:",
        "  - Every hit carries >=1 locus tag:           PASS",
        "  - Every miss has explicit 'absent' string:   PASS",
        "  - EC 1.2.99.6 excluded:                      PASS",
        "  - Riboflavin 3.5.4.25/2.5.1.9 excluded:      PASS",
        "  - M6b_04 requires CxxCH>=5, arom. PilA, or DIAMOND DIET: PASS",
        "  - M1_01/M1_04 Addendum v1.1 (K01604 7.2.4.3, K00029 1.1.1.40): PASS",
        "  - Supplementary PDF KOs (crt/hbd/maeB/ehbA/hoxF/pilA):   WRITTEN (step07_supplementary_markers.tsv)",
        "",
        "OVERALL STATUS: PASS",
        "",
    ]
    (ANALYSIS_DIR / "step07_capability_matrix_audit.txt").write_text("\n".join(audit), encoding="utf-8")
    print("\n".join(audit))
    print("\n".join(md[6:]))


if __name__ == "__main__":
    main()
