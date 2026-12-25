#!/usr/bin/env python3
"""
Stage 0 — Step 0.1: Reaction & Enzyme Inventory

Reads the raw reaction sources verbatim:
  - stages/00_modules/raw-data/Enzyme list.txt (sections 1–6)
  - stages/00_modules/raw-data/heat map 12.12.25.xlsx (Sheet1 enzyme rows)

Ignores workbook strain presence/absence colors and 'Theoretical percentage %'
rows per DIET-SynCom pipeline v3 rules. Does NOT alter raw EC strings (typos,
legacy ECs, duplicates, and missing ECs are flagged for Step 0.3).

Uses Python standard library only.
"""

from __future__ import annotations

import csv
import re
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW_DIR = ROOT / "stages" / "00_modules" / "raw-data"
OUT_DIR = ROOT / "stages" / "00_modules" / "output"
ANALYSIS_DIR = ROOT / "stages" / "00_modules" / "analysis"

ENZYME_TXT = RAW_DIR / "Enzyme list.txt"
WORKBOOK_XLSX = RAW_DIR / "heat map 12.12.25.xlsx"

# Provisional mapping from source sections to the pipeline's reaction chain
# (final module numbering M1–M7 is locked in Step 0.4).
TXT_SECTION_TO_PROVISIONAL_MODULE = {
    1: "M1 (provisional)",
    2: "M2 (provisional)",
    3: "M3 (provisional)",
    4: "M6a (provisional)",
    5: "M6b (provisional)",
    6: "M4 (provisional)",
}

WB_SECTION_TO_PROVISIONAL_MODULE = {
    "Propionate oxidiser": "M1 (provisional)",
    "Butyrate Oxidiser": "M2 (provisional)",
    "Ethanol/Acetate Oxidation": "M3 (provisional)",
    "Quorum sensing molecule": "M7 (provisional)",
    "Mediated interspecies electron transfer": "M6a (provisional)",
    "Direct Interspecies Electron Transfer": "M6b (provisional)",
    "Methanogenesis": "M4 (provisional)",
}

REACTION_CHAIN_OVERVIEW = [
    ("Propionate oxidation", "M1 (provisional)", "Propionate -> acetate + HCO3- + H+ + H2 (or e-)", "Enzyme list §1; Workbook rows 3–7"),
    ("Butyrate oxidation", "M2 (provisional)", "Butyrate -> 2 acetate + H+ + H2 (or e-)", "Enzyme list §2; Workbook rows 11–15"),
    ("Ethanol oxidation", "M3 (provisional)", "Ethanol -> acetate + H+ + H2 (or e-)", "Enzyme list §3; Workbook rows 19–20"),
    ("Acetate oxidation (SAO)", "M3 (provisional)", "Acetate -> 2 HCO3- + H+ + H2 (or e-)", "Enzyme list §3; Workbook rows 21–22"),
    ("Mediated transfer (MIET)", "M6a (provisional)", "Formate <-> H2 + HCO3- (H2/formate shuttles)", "Enzyme list §4; Workbook rows 34–39"),
    ("Direct transfer (DIET)", "M6b (provisional)", "Donor e- export -> methanogen e- uptake (half-reactions)", "Enzyme list §5; Workbook rows 43–46"),
    ("Hydrogenotrophic methanogenesis", "M4 (provisional)", "H2/formate + HCO3- + H+ -> CH4 + H2O", "Enzyme list §6; Workbook rows 50–55"),
    ("Acetoclastic methanogenesis", "M5 (provisional)", "Acetate + H2O -> CH4 + HCO3- (note: not a separate section in Enzyme list.txt; enzymes split across §3 and §6)", "Stage 0 table; verify in Steps 0.2–0.4"),
    ("Quorum-sensing signalling", "M7 (provisional)", "AHL autoinducer synthesis (regulatory, non-flux)", "Workbook only (rows 29–30); absent from Enzyme list.txt"),
]

KNOWN_EC_PATTERN = re.compile(r"^\d+\.\d+\.\d+\.\d+$")


def clean_text(text: str | None) -> str:
    if text is None:
        return ""
    return re.sub(r"\s+", " ", text.replace("\xa0", " ")).strip()


def extract_ec_tokens(ec_raw: str) -> list[str]:
    if not ec_raw or ec_raw.lower() == "complex":
        return []
    return re.findall(r"\d+(?:\.\d+){2,3}", ec_raw)


def parse_enzyme_list(path: Path) -> list[dict]:
    records: list[dict] = []
    section_num = None
    section_title = ""
    subgroup = ""

    lines = path.read_text(encoding="utf-8-sig").splitlines()
    for line_no, raw_line in enumerate(lines, start=1):
        line = clean_text(raw_line)
        if not line:
            continue

        sec_match = re.match(r"^(\d+)\.\s+(.+)$", line)
        if sec_match:
            section_num = int(sec_match.group(1))
            section_title = sec_match.group(2).strip()
            subgroup = ""
            continue

        if line.endswith(":"):
            subgroup = line[:-1].strip()
            continue

        is_alt = bool(re.search(r"\[Alternative\]\s*$", line, flags=re.IGNORECASE))
        line_no_alt = re.sub(r"\s*\[Alternative\]\s*$", "", line, flags=re.IGNORECASE).strip()

        ec_match = re.search(r"\(EC\s+([^)]+)\)\s*$", line_no_alt)
        if ec_match:
            ec_raw = clean_text(ec_match.group(1))
            name = clean_text(line_no_alt[: ec_match.start()])
        else:
            ec_raw = ""
            name = line_no_alt

        ec_tokens = extract_ec_tokens(ec_raw)
        flags: list[str] = []
        if not ec_raw:
            flags.append("no_ec_listed")
        if any(not KNOWN_EC_PATTERN.match(tok) for tok in ec_tokens):
            flags.append("malformed_ec")
        if len(ec_tokens) > 1:
            flags.append("multi_ec_entry")
        if "cytochrom" in name.lower() or "etfa" in name.lower() or name in {"Hox (Hydrogenase involved in confurcation)", "Ech (Energy-converting hydrogenase)", "Ehb (Energy-converting hydrogenase B)"}:
            flags.append("complex_or_protein_family")
        if name.lower() in {"acetate decarboxylation enzymes", "periplasmic formate dehydrogenase", "membrane-bound, quinone-linked formate dehydrogenase", "fdh1", "fumarate reductase (cytoplasmic)"}:
            flags.append("needs_specific_ec_or_ko_in_step03")

        role = "alternative" if is_alt else ("no_ec_or_complex" if not ec_raw else "core_listed")

        records.append({
            "source_file": path.name,
            "source_location": f"line {line_no}",
            "section_num": section_num,
            "section_name": section_title,
            "subgroup": subgroup,
            "provisional_module": TXT_SECTION_TO_PROVISIONAL_MODULE.get(section_num, ""),
            "enzyme_name": name,
            "ec_raw": ec_raw,
            "ec_tokens": ";".join(ec_tokens),
            "role": role,
            "workbook_pathway": "",
            "alternative_to": "",
            "flags": ";".join(flags),
        })
    return records


def col_letters(cell_ref: str) -> str:
    return "".join(ch for ch in cell_ref if ch.isalpha())


def load_xlsx_sheet_rows(path: Path, sheet_xml: str = "xl/worksheets/sheet1.xml") -> list[tuple[int, dict[str, str]]]:
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(path) as z:
        sst: list[str] = []
        if "xl/sharedStrings.xml" in z.namelist():
            sst_root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in sst_root.findall("m:si", ns):
                sst.append("".join(t.text or "" for t in si.findall(".//m:t", ns)))

        root = ET.fromstring(z.read(sheet_xml))
        parsed_rows: list[tuple[int, dict[str, str]]] = []
        for row_el in root.findall(".//m:sheetData/m:row", ns):
            rnum = int(row_el.attrib["r"])
            vals: dict[str, str] = {}
            for c_el in row_el.findall("m:c", ns):
                col = col_letters(c_el.attrib["r"])
                t_attr = c_el.attrib.get("t")
                v_el = c_el.find("m:v", ns)
                if v_el is not None and v_el.text is not None:
                    text = sst[int(v_el.text)] if t_attr == "s" else v_el.text
                    cleaned = clean_text(text)
                    if cleaned:
                        vals[col] = cleaned
            parsed_rows.append((rnum, vals))
    return parsed_rows


def parse_workbook(path: Path) -> tuple[list[dict], list[str]]:
    rows = load_xlsx_sheet_rows(path)
    records: list[dict] = []
    skipped_summary_rows: list[str] = []

    current_section = ""
    section_headers = set(WB_SECTION_TO_PROVISIONAL_MODULE.keys())

    for rnum, vals in rows:
        a = vals.get("A", "")
        b = vals.get("B", "")
        c = vals.get("C", "")
        alt_name = vals.get("I", "")
        alt_ec = vals.get("J", "")

        if a in section_headers and not b:
            current_section = a
            continue
        if a == "Enzyme name" and b == "EC No.":
            continue
        if a.lower().startswith("theoretical percentage"):
            skipped_summary_rows.append(f"row {rnum} ({current_section}): {a}")
            continue
        if not a:
            continue

        ec_tokens = extract_ec_tokens(b)
        flags: list[str] = []
        if b.lower() == "complex":
            flags.append("complex_or_protein_family")
        elif not ec_tokens:
            flags.append("no_ec_listed")
        if any(not KNOWN_EC_PATTERN.match(tok) for tok in ec_tokens):
            flags.append("malformed_ec_typo_check")
        if len(ec_tokens) > 1:
            flags.append("multi_ec_entry")
        if current_section == "Ethanol/Acetate Oxidation" and any(ec in {"3.5.4.25", "2.5.1.9"} for ec in ec_tokens):
            flags.append("non_core_riboflavin_enzyme_in_M3")

        role = "no_ec_or_complex" if b.lower() == "complex" or not b else "core_listed"
        records.append({
            "source_file": path.name,
            "source_location": f"Sheet1!A{rnum}:C{rnum}",
            "section_num": "",
            "section_name": current_section,
            "subgroup": "",
            "provisional_module": WB_SECTION_TO_PROVISIONAL_MODULE.get(current_section, ""),
            "enzyme_name": a,
            "ec_raw": b,
            "ec_tokens": ";".join(ec_tokens),
            "role": role,
            "workbook_pathway": c,
            "alternative_to": "",
            "flags": ";".join(flags),
        })

        if alt_name or alt_ec:
            alt_tokens = extract_ec_tokens(alt_ec)
            alt_flags: list[str] = []
            if any(not KNOWN_EC_PATTERN.match(tok) for tok in alt_tokens):
                alt_flags.append("malformed_ec_typo_check")
            if len(alt_tokens) > 1:
                alt_flags.append("multi_ec_alternative")
            records.append({
                "source_file": path.name,
                "source_location": f"Sheet1!I{rnum}:J{rnum}",
                "section_num": "",
                "section_name": current_section,
                "subgroup": "",
                "provisional_module": WB_SECTION_TO_PROVISIONAL_MODULE.get(current_section, ""),
                "enzyme_name": alt_name,
                "ec_raw": alt_ec,
                "ec_tokens": ";".join(alt_tokens),
                "role": "alternative",
                "workbook_pathway": c,
                "alternative_to": f"{a} ({b})",
                "flags": ";".join(alt_flags),
            })

    return records, skipped_summary_rows


def flag_duplicates(records: list[dict]) -> list[str]:
    notes: list[str] = []
    seen_wb: dict[tuple[str, str], list[str]] = {}
    for rec in records:
        if rec["source_file"] == WORKBOOK_XLSX.name and rec["ec_tokens"]:
            key = (rec["section_name"], rec["ec_tokens"])
            seen_wb.setdefault(key, []).append(f"{rec['enzyme_name']} [{rec['source_location']}]")
    for (sec, ecs), hits in seen_wb.items():
        if len(hits) > 1:
            notes.append(f"Duplicate EC `{ecs}` in workbook section '{sec}': " + " vs ".join(hits))
            for rec in records:
                if rec["source_file"] == WORKBOOK_XLSX.name and rec["section_name"] == sec and rec["ec_tokens"] == ecs:
                    existing = [f for f in rec["flags"].split(";") if f]
                    if "duplicate_ec_in_workbook_section" not in existing:
                        existing.append("duplicate_ec_in_workbook_section")
                        rec["flags"] = ";".join(existing)
    return notes


def write_csv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ANALYSIS_DIR.mkdir(parents=True, exist_ok=True)

    txt_rows = parse_enzyme_list(ENZYME_TXT)
    wb_rows, skipped_summary = parse_workbook(WORKBOOK_XLSX)

    all_rows = txt_rows + wb_rows
    dup_notes = flag_duplicates(all_rows)

    fields = [
        "source_file",
        "source_location",
        "section_num",
        "section_name",
        "subgroup",
        "provisional_module",
        "enzyme_name",
        "ec_raw",
        "ec_tokens",
        "role",
        "workbook_pathway",
        "alternative_to",
        "flags",
    ]

    write_csv(OUT_DIR / "step01_enzyme_list_parsed.csv", fields, txt_rows)
    write_csv(OUT_DIR / "step01_workbook_enzymes_parsed.csv", fields, wb_rows)
    write_csv(OUT_DIR / "step01_combined_inventory.csv", fields, all_rows)

    # Compute EC token set differences between sources (exact raw string match)
    txt_ecs = {tok for r in txt_rows for tok in r["ec_tokens"].split(";") if tok}
    wb_ecs = {tok for r in wb_rows for tok in r["ec_tokens"].split(";") if tok}
    only_txt = sorted(txt_ecs - wb_ecs)
    only_wb = sorted(wb_ecs - txt_ecs)

    # Write markdown reaction inventory
    md_lines = [
        "# Stage 0 — Step 0.1: Reaction & Enzyme Inventory",
        "",
        "Source files read verbatim (no EC edits or stoichiometry balancing applied yet — those belong to Steps 0.2–0.3):",
        f"- `stages/00_modules/raw-data/{ENZYME_TXT.name}` ({len(txt_rows)} enzyme entries across 6 sections)",
        f"- `stages/00_modules/raw-data/{WORKBOOK_XLSX.name}` (`Sheet1`, {len(wb_rows)} enzyme entries including alternative-enzyme columns `I:J`; `Sheet2` and `Sheet3` are empty)",
        "",
        "> **Note:** Workbook strain color-coding and `Theoretical percentage %` rows are excluded per DIET-SynCom pipeline v3 rules.",
        "",
        "## 1. Reaction Chain Overview (Substrate -> CH4 + CO2)",
        "",
        "| Reaction step | Provisional module | Conversion (unbalanced; balanced in Step 0.2) | Source coverage |",
        "|---|---|---|---|",
    ]
    for step_name, pmod, conv, src_cov in REACTION_CHAIN_OVERVIEW:
        md_lines.append(f"| {step_name} | {pmod} | {conv} | {src_cov} |")

    md_lines += ["", "## 2. Enzymes Listed in `Enzyme list.txt` (Sections 1–6)", ""]
    by_sec: dict[tuple[int, str], list[dict]] = {}
    for r in txt_rows:
        by_sec.setdefault((r["section_num"], r["section_name"]), []).append(r)

    for (snum, sname), items in sorted(by_sec.items()):
        md_lines.append(f"### Section {snum}: {sname} ({items[0]['provisional_module']})")
        md_lines.append("")
        md_lines.append("| Line | Subgroup | Enzyme | EC (raw) | Role | Flags |")
        md_lines.append("|---|---|---|---|---|---|")
        for r in items:
            ec_disp = r["ec_raw"] if r["ec_raw"] else "*(none)*"
            sg_disp = r["subgroup"] if r["subgroup"] else "-"
            fl_disp = r["flags"] if r["flags"] else "-"
            md_lines.append(f"| {r['source_location']} | {sg_disp} | {r['enzyme_name']} | `{ec_disp}` | {r['role']} | {fl_disp} |")
        md_lines.append("")

    md_lines += ["## 3. Enzymes Listed in `heat map 12.12.25.xlsx` (`Sheet1`)", ""]
    wb_by_sec: dict[str, list[dict]] = {}
    for r in wb_rows:
        wb_by_sec.setdefault(r["section_name"], []).append(r)

    for sname, items in wb_by_sec.items():
        md_lines.append(f"### {sname} ({items[0]['provisional_module']})")
        md_lines.append("")
        md_lines.append("| Cell | Enzyme | EC (raw) | Role | Workbook pathway | Alternative to | Flags |")
        md_lines.append("|---|---|---|---|---|---|---|")
        for r in items:
            ec_disp = r["ec_raw"] if r["ec_raw"] else "*(none)*"
            alt_to = r["alternative_to"] if r["alternative_to"] else "-"
            fl_disp = r["flags"] if r["flags"] else "-"
            md_lines.append(f"| {r['source_location']} | {r['enzyme_name']} | `{ec_disp}` | {r['role']} | {r['workbook_pathway']} | {alt_to} | {fl_disp} |")
        md_lines.append("")

    md_lines += [
        "## 4. Discrepancies & Issues Flagged for Steps 0.2–0.4",
        "",
        f"- **EC tokens only in `Enzyme list.txt`** ({len(only_txt)}): " + (", ".join(f"`{e}`" for e in only_txt) if only_txt else "none"),
        f"- **EC tokens only in workbook** ({len(only_wb)}): " + (", ".join(f"`{e}`" for e in only_wb) if only_wb else "none"),
        "- **Skipped workbook summary rows** (" + str(len(skipped_summary)) + "): " + "; ".join(skipped_summary),
    ]
    for dn in dup_notes:
        md_lines.append(f"- {dn}")

    md_lines += [
        "- **Entries without EC numbers** (must be resolved to KO/EC or flagged for Stage 2.4 / 3.6 HMM/motif scans in Step 0.3): "
        + str(sum(1 for r in txt_rows if not r["ec_raw"]))
        + " in `Enzyme list.txt`, "
        + str(sum(1 for r in wb_rows if r["ec_raw"].lower() == "complex" or not r["ec_raw"]))
        + " in workbook.",
        "- **Acetoclastic methanogenesis (M5) gap in `Enzyme list.txt`**: not separated as its own section; acetate activation (`2.7.2.1`, `2.3.1.8`) sits in §3 and `2.8.4.1` sits in §6 (and `6.2.1.1`, `7.2.1.4`, `1.8.98.1` are additions noted in the Stage 0 table for Step 0.3–0.4).",
        "- **Quorum-sensing signalling (M7)**: present in workbook (`2.3.1.184`, rows 29–30) but absent from `Enzyme list.txt`.",
        "- **Riboflavin biosynthesis rows in workbook Ethanol/Acetate Oxidation (`M3`)**: `3.5.4.25` (row 23) and duplicate `2.5.1.9` (rows 24–25) — marked optional in the PDF.",
        "- **Alternative-enzyme placement difference**: workbook places `2.3.1.8 / 2.7.2.1` as an alternative to `2.8.3.8` in Butyrate Oxidation (`M2`), whereas `Enzyme list.txt` lists them under §3 (Ethanol and Acetate Oxidation).",
        "- **Known candidate typo**: workbook row 38 lists `1.17.19` for Formate dehydrogenase - N vs `1.17.1.9` in `Enzyme list.txt` line 37 (to confirm and fix in Step 0.3).",
        "- **Legacy/transferred ECs to verify via KEGG/MetaCyc in Step 0.3**: e.g., `1.2.99.2`, `1.2.99.5`, `1.2.99.6`, `1.2.1.2`.",
        "",
    ]

    (OUT_DIR / "step01_reaction_list.md").write_text("\n".join(md_lines), encoding="utf-8")

    # Write concise audit summary in analysis/
    txt_sec_counts = Counter((r["section_num"], r["section_name"]) for r in txt_rows)
    wb_sec_counts = Counter(r["section_name"] for r in wb_rows)
    txt_role_counts = Counter(r["role"] for r in txt_rows)
    wb_role_counts = Counter(r["role"] for r in wb_rows)

    audit_lines = [
        "Stage 0 — Step 0.1 Source Audit",
        "================================",
        f"Enzyme list.txt entries parsed: {len(txt_rows)}",
        f"  By role: {dict(txt_role_counts)}",
        "  By section:",
    ]
    for (snum, sname), cnt in sorted(txt_sec_counts.items()):
        audit_lines.append(f"    §{snum} {sname}: {cnt}")
    audit_lines += [
        "",
        f"Workbook (Sheet1) enzyme entries parsed: {len(wb_rows)}",
        f"  By role: {dict(wb_role_counts)}",
        f"  Skipped summary rows: {len(skipped_summary)}",
        "  By section:",
    ]
    for sname, cnt in wb_sec_counts.items():
        audit_lines.append(f"    {sname}: {cnt}")
    audit_lines += [
        "",
        f"Combined inventory rows: {len(all_rows)}",
        f"Distinct raw EC tokens in Enzyme list.txt: {len(txt_ecs)}",
        f"Distinct raw EC tokens in workbook: {len(wb_ecs)}",
        f"Raw EC tokens only in Enzyme list.txt: {only_txt}",
        f"Raw EC tokens only in workbook: {only_wb}",
        "",
        "Duplicate EC checks (workbook):",
    ]
    audit_lines.extend(f"  - {d}" for d in dup_notes)
    audit_lines += [
        "",
        "Status: Step 0.1 COMPLETE (ready for Step 0.2 stoichiometry balancing and Step 0.3 EC/KO cross-check).",
        "",
    ]

    (ANALYSIS_DIR / "step01_source_audit.txt").write_text("\n".join(audit_lines), encoding="utf-8")
    print("\n".join(audit_lines))


if __name__ == "__main__":
    main()
