#!/usr/bin/env python3
"""
Stage 0 — Step 0.3: Cross-Check EC Numbers & Attach KO IDs via KEGG REST API

Reads:
  - stages/00_modules/output/step01_combined_inventory.csv

Queries (with local raw-response caching for full reproducibility):
  - https://rest.kegg.jp/info/kegg
  - https://rest.kegg.jp/get/ec:<EC>
  - https://rest.kegg.jp/link/ko/ec:<EC>

Also verifies the 3 PDF Stage 0 table additions († on PDF p. 4):
  - 6.2.1.1  (acetyl-CoA synthetase, M5 alternative)
  - 7.2.1.4  (Na+-transporting methyltransferase Mtr, M4/M5)
  - 1.8.98.1 (CoB--CoM heterodisulfide reductase Hdr, M4)

Follows 'Transferred to <EC>' chains automatically and maps the documented
workbook typo '1.17.19' -> '1.17.1.9'.

Does NOT run Steps 0.4–0.7 (module ID locking, marker sets R_m, membership rule).
Uses Python standard library only.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import re
import time
import urllib.error
import urllib.request
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW_DIR = ROOT / "stages" / "00_modules" / "raw-data"
CACHE_DIR = RAW_DIR / "kegg_cache"
OUT_DIR = ROOT / "stages" / "00_modules" / "output"
ANALYSIS_DIR = ROOT / "stages" / "00_modules" / "analysis"

STEP01_CSV = OUT_DIR / "step01_combined_inventory.csv"
KEGG_BASE = "https://rest.kegg.jp"

# Documented typo fixes from Step 0.1 audit
KNOWN_TYPO_MAP = {
    "1.17.19": "1.17.1.9",
}

# PDF Stage 0 table additions (†, p. 4) not present in raw Enzyme list / workbook
PDF_ADDITIONS = [
    ("Acetyl-CoA synthetase (PDF † addition, M5)", "6.2.1.1", "M5"),
    ("Na+-transporting methyltransferase Mtr (PDF † addition, M4/M5)", "7.2.1.4", "M4/M5"),
    ("CoB--CoM heterodisulfide reductase Hdr (PDF † addition, M4)", "1.8.98.1", "M4"),
]

# Known handling notes for no-EC / complex / protein-family entries (no invented ECs)
NO_EC_GUIDANCE = {
    "fumarate reductase (cytoplasmic)": "Map to frd/sdh KO (confirm in Stage 2.3) or Stage 2.4 HMM",
    "electron-transferring flavoproteins (etfa, etfb carrier proteins)": "Carrier complex (etfA/etfB); map directly to K03522/K03521 (confirm in Stage 2.3)",
    "etfa/etfb": "Carrier complex (etfA/etfB); map directly to K03522/K03521 (confirm in Stage 2.3)",
    "acetate decarboxylation enzymes": "Generic label; resolved to CODH/ACS + Mtr + Mcr in M5 (confirm in Step 0.4–0.5)",
    "hox (hydrogenase involved in confurcation)": "Hydrogenase complex without single EC; resolve via KO/HMM in Stage 2.3–2.4",
    "ech (energy-converting hydrogenase)": "Hydrogenase complex without single EC; resolve via KO/HMM in Stage 2.3–2.4",
    "ehb (energy-converting hydrogenase b)": "Archaeal hydrogenase complex without single EC; resolve via KO/HMM in Stage 2.3–2.4",
    "periplasmic formate dehydrogenase": "FDH subfamily; resolve via fdh KO/HMM in Stage 2.3–2.4",
    "membrane-bound, quinone-linked formate dehydrogenase": "FDH subfamily; resolve via fdh KO/HMM in Stage 2.3–2.4",
    "fdh1": "FDH isoform label; resolve via fdh KO/HMM in Stage 2.3–2.4",
    "c-type cytochromes (cyt-c)": "No EC; CxxCH multiheme motif scan & HMM in Stage 2.4",
    "cytochrome b:quinone oxidoreductase": "No EC; HMM/BLAST screen in Stage 2.4",
    "iron-sulfur oxidoreductase": "No EC; HMM/BLAST screen in Stage 2.4",
}

EC_RE = re.compile(r"\b\d+\.\d+\.\d+\.\d+\b")


def fetch_cached(url: str, cache_name: str, refresh: bool = False, delay: float = 0.25) -> tuple[int, str, bool]:
    """Return (http_status, body_text, from_cache)."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cache_path = CACHE_DIR / cache_name
    meta_path = CACHE_DIR / f"{cache_name}.meta.json"

    if cache_path.exists() and meta_path.exists() and not refresh:
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        return meta["status"], cache_path.read_text(encoding="utf-8"), True

    time.sleep(delay)
    req = urllib.request.Request(url, headers={"User-Agent": "DIET-SynCom-Stage0-Step03/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=25) as resp:
            status = resp.status
            body = resp.read().decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        status = e.code
        body = ""
    except urllib.error.URLError as e:
        raise RuntimeError(f"Network error fetching {url}: {e}") from e

    cache_path.write_text(body, encoding="utf-8")
    meta_path.write_text(
        json.dumps(
            {
                "url": url,
                "status": status,
                "retrieved_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    return status, body, False


def parse_kegg_ec_entry(text: str) -> dict:
    """Parse KEGG /get/ec:<EC> flat-file text."""
    fields: dict[str, list[str]] = {}
    current_key = None
    for line in text.splitlines():
        if line.startswith("///"):
            break
        if not line.strip():
            continue
        if not line[0].isspace():
            parts = line.split(None, 1)
            current_key = parts[0]
            val = parts[1].strip() if len(parts) > 1 else ""
            fields.setdefault(current_key, []).append(val)
        elif current_key:
            fields[current_key].append(line.strip())

    entry_line = " ".join(fields.get("ENTRY", [])).strip()
    name = " ".join(fields.get("NAME", [])).strip()
    sysname = " ".join(fields.get("SYSNAME", [])).strip()
    comment = " ".join(fields.get("COMMENT", [])).strip()
    orthology_lines = fields.get("ORTHOLOGY", [])
    orth_kos = sorted({m for ln in orthology_lines for m in re.findall(r"\bK\d{5}\b", ln)})
    pathway_lines = fields.get("PATHWAY", [])
    pathways = sorted({m for ln in pathway_lines for m in re.findall(r"\b(?:map|ec)\d{5}\b", ln)})

    # Only inspect ENTRY + NAME (not prose COMMENT like "electrons are transferred to ferredoxin")
    is_obsolete = bool(re.search(r"\bObsolete\b", entry_line, re.IGNORECASE))
    transferred_to: list[str] = []
    status = "ACTIVE"

    if re.search(r"deleted\s+entry", name, re.IGNORECASE):
        status = "DELETED"
    elif re.search(r"\btransferred\s+to\b", name, re.IGNORECASE):
        status = "TRANSFERRED"
        for m in re.finditer(r"transferred\s+to\s+([0-9.,\s]+(?:and\s+[0-9.]+)?)", name, re.IGNORECASE):
            transferred_to.extend(EC_RE.findall(m.group(1)))
        transferred_to = sorted(set(transferred_to))
    elif is_obsolete:
        status = "OBSOLETE"

    return {
        "name": name.rstrip(";"),
        "sysname": sysname,
        "comment_snippet": comment[:220],
        "orthology_kos": orth_kos,
        "pathways": pathways,
        "status": status,
        "transferred_to": transferred_to,
    }


def parse_kegg_link_ko(text: str) -> list[str]:
    kos = set()
    for line in text.splitlines():
        parts = line.strip().split("\t")
        if len(parts) == 2 and parts[1].startswith("ko:"):
            kos.add(parts[1].replace("ko:", ""))
    return sorted(kos)


def fetch_ec_record(ec: str, refresh: bool, stats: Counter) -> dict:
    safe = ec.replace(".", "_")
    st_get, body_get, cached_get = fetch_cached(f"{KEGG_BASE}/get/ec:{ec}", f"get_ec_{safe}.txt", refresh=refresh)
    stats["cache_hits" if cached_get else "live_queries"] += 1

    if st_get == 404 or not body_get.strip():
        return {
            "ec": ec,
            "http_status": st_get,
            "kegg_status": "NOT_FOUND",
            "name": "",
            "sysname": "",
            "kos_from_entry": [],
            "kos_from_link": [],
            "kos_merged": [],
            "pathways": [],
            "transferred_to": [],
            "comment_snippet": "",
        }

    parsed = parse_kegg_ec_entry(body_get)
    st_lnk, body_lnk, cached_lnk = fetch_cached(f"{KEGG_BASE}/link/ko/ec:{ec}", f"link_ko_ec_{safe}.tsv", refresh=refresh)
    stats["cache_hits" if cached_lnk else "live_queries"] += 1
    link_kos = parse_kegg_link_ko(body_lnk) if st_lnk == 200 else []

    merged_kos = sorted(set(parsed["orthology_kos"]) | set(link_kos))
    return {
        "ec": ec,
        "http_status": st_get,
        "kegg_status": parsed["status"],
        "name": parsed["name"],
        "sysname": parsed["sysname"],
        "kos_from_entry": parsed["orthology_kos"],
        "kos_from_link": link_kos,
        "kos_merged": merged_kos,
        "pathways": parsed["pathways"],
        "transferred_to": parsed["transferred_to"],
        "comment_snippet": parsed["comment_snippet"],
    }


def resolve_ec_chain(raw_ec: str, records: dict[str, dict], refresh: bool, stats: Counter) -> tuple[list[str], str]:
    """Return (current_ec_list, resolution_note)."""
    if raw_ec in KNOWN_TYPO_MAP:
        fixed = KNOWN_TYPO_MAP[raw_ec]
        if fixed not in records:
            records[fixed] = fetch_ec_record(fixed, refresh, stats)
        # Follow transfer if target itself transferred
        sub_curr, sub_note = resolve_ec_chain(fixed, records, refresh, stats)
        note = f"Typo fix {raw_ec} -> {fixed}"
        if sub_note:
            note += f"; {sub_note}"
        return sub_curr, note

    visited: set[str] = set()
    frontier = [raw_ec]
    final_ecs: list[str] = []
    notes: list[str] = []

    depth = 0
    while frontier and depth < 4:
        next_frontier: list[str] = []
        for ec in frontier:
            if ec in visited:
                continue
            visited.add(ec)
            if ec not in records:
                records[ec] = fetch_ec_record(ec, refresh, stats)
            rec = records[ec]
            if rec["kegg_status"] == "TRANSFERRED" and rec["transferred_to"]:
                notes.append(f"{ec} transferred to {','.join(rec['transferred_to'])}")
                next_frontier.extend(rec["transferred_to"])
            elif rec["kegg_status"] == "ACTIVE":
                final_ecs.append(ec)
            else:
                # DELETED, OBSOLETE, NOT_FOUND, or TRANSFERRED without target EC
                final_ecs.append(ec)
                if rec["kegg_status"] != "ACTIVE":
                    notes.append(f"{ec} status={rec['kegg_status']}")
        frontier = next_frontier
        depth += 1

    return sorted(set(final_ecs)), "; ".join(notes)


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--refresh", action="store_true", help="Ignore local KEGG cache and re-query API")
    args = ap.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ANALYSIS_DIR.mkdir(parents=True, exist_ok=True)
    stats: Counter = Counter()

    # 1. Fetch KEGG release metadata
    st_info, info_text, cached_info = fetch_cached(f"{KEGG_BASE}/info/kegg", "info_kegg.txt", refresh=args.refresh)
    stats["cache_hits" if cached_info else "live_queries"] += 1
    if st_info != 200:
        raise RuntimeError(f"Failed to query KEGG info endpoint (HTTP {st_info})")

    # Extract release dates for enzyme & ko
    enzyme_rel = ""
    ko_rel = ""
    for ln in info_text.splitlines():
        if "\tenzyme " in ln or ln.strip().startswith("enzyme"):
            enzyme_rel = ln.strip()
        if "\tko " in ln or ln.strip().startswith("ko "):
            ko_rel = ln.strip()

    # 2. Load Step 0.1 combined inventory
    with STEP01_CSV.open(encoding="utf-8") as fh:
        inv_rows = list(csv.DictReader(fh))

    raw_ecs_from_s01 = sorted({tok for r in inv_rows for tok in r["ec_tokens"].split(";") if tok})
    pdf_add_ecs = [ec for _, ec, _ in PDF_ADDITIONS]

    all_initial_ecs = sorted(set(raw_ecs_from_s01) | set(pdf_add_ecs))
    records: dict[str, dict] = {}
    for ec in all_initial_ecs:
        records[ec] = fetch_ec_record(ec, args.refresh, stats)

    # 3. Resolve typo & transfer chains
    ec_rows: list[dict] = []
    ec_to_resolved: dict[str, tuple[list[str], list[str], str]] = {}

    for ec in all_initial_ecs:
        rec = records[ec]
        src_origin = []
        if ec in raw_ecs_from_s01:
            src_origin.append("step01_raw")
        if ec in pdf_add_ecs:
            src_origin.append("pdf_stage0_addition")
        origin_str = "+".join(src_origin)

        curr_ecs, res_note = resolve_ec_chain(ec, records, args.refresh, stats)
        # Merge KOs from current active EC(s) + raw EC if active/missing
        kos_curr = sorted({ko for cec in curr_ecs for ko in records[cec]["kos_merged"]})
        if not kos_curr:
            kos_curr = rec["kos_merged"]

        if ec in KNOWN_TYPO_MAP:
            overall_status = "TYPO_CORRECTED"
        elif rec["kegg_status"] == "TRANSFERRED":
            overall_status = "TRANSFERRED_UPDATED"
        elif rec["kegg_status"] == "ACTIVE" and kos_curr:
            overall_status = "VERIFIED_ACTIVE_WITH_KO"
        elif rec["kegg_status"] == "ACTIVE" and not kos_curr:
            overall_status = "VERIFIED_ACTIVE_NO_KO"
        else:
            overall_status = rec["kegg_status"]

        curr_names = " | ".join(
            f"{cec}: {records[cec]['name']}" for cec in curr_ecs if records[cec]["name"]
        )
        pw_count = sum(len(records[cec]["pathways"]) for cec in curr_ecs)

        ec_to_resolved[ec] = (curr_ecs, kos_curr, overall_status)
        ec_rows.append({
            "raw_ec": ec,
            "origin": origin_str,
            "raw_kegg_status": rec["kegg_status"],
            "verification_status": overall_status,
            "current_ec": ";".join(curr_ecs),
            "kegg_name": curr_names if curr_names else rec["name"],
            "ko_ids": ";".join(kos_curr),
            "ko_count": len(kos_curr),
            "pathway_count": pw_count,
            "resolution_note": res_note,
            "metacyc_check": "pending_manual_web_check",
        })

    # Add rows for any transfer target ECs not originally in all_initial_ecs
    extra_targets = sorted(set(records.keys()) - set(all_initial_ecs))
    for tec in extra_targets:
        rec = records[tec]
        ec_rows.append({
            "raw_ec": tec,
            "origin": "transfer_target_fetched",
            "raw_kegg_status": rec["kegg_status"],
            "verification_status": "VERIFIED_ACTIVE_WITH_KO" if (rec["kegg_status"] == "ACTIVE" and rec["kos_merged"]) else rec["kegg_status"],
            "current_ec": tec,
            "kegg_name": f"{tec}: {rec['name']}" if rec["name"] else "",
            "ko_ids": ";".join(rec["kos_merged"]),
            "ko_count": len(rec["kos_merged"]),
            "pathway_count": len(rec["pathways"]),
            "resolution_note": "Auto-fetched as transfer target",
            "metacyc_check": "pending_manual_web_check",
        })

    ec_fields = list(ec_rows[0].keys())
    write_tsv(OUT_DIR / "step03_ec_verification.tsv", ec_fields, ec_rows)

    # 4. Build de-duplicated enzyme-level EC -> KO mapping table
    # Group Step 0.1 rows by canonical key: (provisional_module, raw_ec_tokens) when ECs exist,
    # else (provisional_module, lowercased enzyme_name) for no-EC entries.
    grouped: dict[tuple[str, str], dict] = {}
    for r in inv_rows:
        ec_toks = [t for t in r["ec_tokens"].split(";") if t]
        if ec_toks:
            norm_toks = [KNOWN_TYPO_MAP.get(t, t) for t in ec_toks]
            key = (r["provisional_module"], "EC:" + ";".join(norm_toks))
        else:
            key = (r["provisional_module"], "NAME:" + r["enzyme_name"].lower())

        entry = grouped.setdefault(key, {
            "provisional_module": r["provisional_module"],
            "enzyme_names": [],
            "sources": [],
            "roles": set(),
            "raw_ec_tokens": set(),
            "flags": set(),
        })
        if r["enzyme_name"] not in entry["enzyme_names"]:
            entry["enzyme_names"].append(r["enzyme_name"])
        src_ref = f"{r['source_file']}:{r['source_location']}"
        if src_ref not in entry["sources"]:
            entry["sources"].append(src_ref)
        entry["roles"].add(r["role"])
        entry["raw_ec_tokens"].update(ec_toks)
        for fl in r["flags"].split(";"):
            if fl:
                entry["flags"].add(fl)

    mapping_rows: list[dict] = []
    for (_, key_body), g in sorted(grouped.items()):
        raw_ecs = sorted(g["raw_ec_tokens"])
        if raw_ecs:
            curr_ecs = sorted({c for re_c in raw_ecs for c in ec_to_resolved[re_c][0]})
            kos = sorted({k for re_c in raw_ecs for k in ec_to_resolved[re_c][1]})
            statuses = sorted({ec_to_resolved[re_c][2] for re_c in raw_ecs})
            if not kos:
                handling = "NEEDS_KO_OR_STAGE_2.4_CHECK"
            elif any(s in {"TRANSFERRED_UPDATED", "TYPO_CORRECTED"} for s in statuses):
                handling = "UPDATED_EC_WITH_KO"
            else:
                handling = "VERIFIED_EC_WITH_KO"
            note = "; ".join(statuses)
        else:
            curr_ecs = []
            kos = []
            handling = "NO_EC_RESOLVE_KO_OR_STAGE_2.4_HMM"
            lname = g["enzyme_names"][0].lower()
            note = NO_EC_GUIDANCE.get(lname, "No EC listed; resolve via KO/HMM in Stage 2.3–2.4")

        mapping_rows.append({
            "provisional_module": g["provisional_module"],
            "enzyme_label": " / ".join(g["enzyme_names"]),
            "roles_in_raw": ";".join(sorted(g["roles"])),
            "raw_ecs": ";".join(raw_ecs) if raw_ecs else "none",
            "current_ecs": ";".join(curr_ecs) if curr_ecs else "none",
            "ko_ids": ";".join(kos) if kos else "none",
            "ko_count": len(kos),
            "mapping_status": handling,
            "notes": note,
            "source_refs": "; ".join(g["sources"]),
        })

    # Append the 3 PDF Stage 0 † additions
    for label, ec, mod in PDF_ADDITIONS:
        curr_ecs, kos, st = ec_to_resolved[ec]
        mapping_rows.append({
            "provisional_module": f"{mod} (PDF addition)",
            "enzyme_label": label,
            "roles_in_raw": "pdf_addition",
            "raw_ecs": ec,
            "current_ecs": ";".join(curr_ecs),
            "ko_ids": ";".join(kos) if kos else "none",
            "ko_count": len(kos),
            "mapping_status": "VERIFIED_EC_WITH_KO" if kos else "NEEDS_KO_OR_STAGE_2.4_CHECK",
            "notes": st,
            "source_refs": "PDF Stage 0 table (p. 4, †)",
        })

    map_fields = list(mapping_rows[0].keys())
    write_tsv(OUT_DIR / "step03_enzyme_ec_ko_mapping.tsv", map_fields, mapping_rows)

    # 5. Summary stats & report
    status_counts = Counter(r["verification_status"] for r in ec_rows if r["origin"] != "transfer_target_fetched")
    map_counts = Counter(r["mapping_status"] for r in mapping_rows)
    transferred_rows = [r for r in ec_rows if r["verification_status"] in {"TRANSFERRED_UPDATED", "TYPO_CORRECTED", "DELETED", "OBSOLETE", "NOT_FOUND"}]
    no_ko_rows = [r for r in ec_rows if r["origin"] != "transfer_target_fetched" and r["ko_count"] == 0]

    retrieved_utc = dt.datetime.now(dt.timezone.utc).isoformat()
    audit_lines = [
        "Stage 0 — Step 0.3 KEGG EC & KO Verification Audit",
        "==================================================",
        f"Run timestamp (UTC): {retrieved_utc}",
        f"KEGG release lines:  {enzyme_rel} | {ko_rel}",
        f"Cache directory:     stages/00_modules/raw-data/kegg_cache/",
        f"API stats:           live_queries={stats['live_queries']}, cache_hits={stats['cache_hits']}",
        "",
        f"Unique input ECs checked (43 Step 0.1 + 3 PDF † additions): {len(all_initial_ecs)}",
        f"Extra transfer-target ECs auto-fetched:                     {len(extra_targets)} ({extra_targets})",
        f"EC verification status counts:                              {dict(status_counts)}",
        f"De-duplicated enzyme mapping rows:                          {len(mapping_rows)}",
        f"Enzyme mapping status counts:                               {dict(map_counts)}",
        "",
        "Key EC corrections / transfers / non-active entries:",
    ]
    for r in transferred_rows:
        audit_lines.append(
            f"  - {r['raw_ec']} -> {r['current_ec']} [{r['verification_status']}] "
            f"KO={r['ko_ids'] or 'none'} ({r['resolution_note']})"
        )
    if no_ko_rows:
        audit_lines += ["", "Checked ECs returning 0 KO IDs:"]
        for r in no_ko_rows:
            audit_lines.append(f"  - {r['raw_ec']} [{r['verification_status']}] {r['kegg_name']}")
    else:
        audit_lines += ["", "Checked ECs returning 0 KO IDs: none"]

    audit_lines += [
        "",
        "MetaCyc note: MetaCyc has no unauthenticated bulk REST API; all rows are marked",
        "  'pending_manual_web_check' for optional spot-checking in Step 0.3 / Stage 2.3.",
        "",
        "Status: Step 0.3 KEGG verification COMPLETE.",
        "",
    ]
    (ANALYSIS_DIR / "step03_kegg_audit.txt").write_text("\n".join(audit_lines), encoding="utf-8")

    # Markdown report
    md = [
        "# Stage 0 — Step 0.3: EC Number & KO ID Verification (KEGG Live Check)",
        "",
        f"- **Run timestamp (UTC):** `{retrieved_utc}`",
        f"- **KEGG release:** `{enzyme_rel}` · `{ko_rel}`",
        f"- **Cached raw API responses:** `stages/00_modules/raw-data/kegg_cache/` (re-runs work fully offline)",
        f"- **MetaCyc note:** No unauthenticated bulk REST API is available; `metacyc_check` is marked `pending_manual_web_check` so spot-checks remain transparent.",
        "",
        "## 1. Corrections, Transfers & Non-Active EC Numbers",
        "",
        "| Raw EC | Status | Current EC | Verified KEGG Name | KO IDs | Note |",
        "|---|---|---|---|---|---|",
    ]
    for r in transferred_rows:
        md.append(
            f"| `{r['raw_ec']}` | {r['verification_status']} | `{r['current_ec']}` | "
            f"{r['kegg_name']} | `{r['ko_ids'] or 'none'}` | {r['resolution_note']} |"
        )

    md += [
        "",
        "## 2. Full EC Verification Table (46 input ECs + transfer targets)",
        "",
        "| Raw EC | Origin | Status | Current EC | KO IDs | Pathways |",
        "|---|---|---|---|---|---|",
    ]
    for r in ec_rows:
        md.append(
            f"| `{r['raw_ec']}` | {r['origin']} | {r['verification_status']} | `{r['current_ec']}` | "
            f"`{r['ko_ids'] or 'none'}` | {r['pathway_count']} |"
        )

    md += [
        "",
        "## 3. Summary Counts",
        "",
        f"- **Input ECs verified:** {len(all_initial_ecs)} (43 from Step 0.1 + 3 PDF `†` additions: `6.2.1.1`, `7.2.1.4`, `1.8.98.1`)",
        f"- **Extra transfer targets auto-fetched:** {len(extra_targets)}",
        f"- **ECs with 0 KO IDs:** {len(no_ko_rows)}",
        f"- **De-duplicated enzyme mapping rows:** {len(mapping_rows)} (written to `step03_enzyme_ec_ko_mapping.tsv`)",
        "",
        "*(Workbook duplicates `2.5.1.9` and `2.3.1.184` are merged into single entries in `step03_enzyme_ec_ko_mapping.tsv`; no-EC entries are preserved explicitly for KO confirmation in Stage 2.3 and HMM/motif scans in Stage 2.4.)*",
        "",
    ]
    (OUT_DIR / "step03_ec_ko_report.md").write_text("\n".join(md), encoding="utf-8")

    print("\n".join(audit_lines))


if __name__ == "__main__":
    main()
