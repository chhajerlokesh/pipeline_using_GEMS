#!/usr/bin/env python3
"""
Stage 0 — Step 0.3 (Companion): Live MetaCyc Cross-Check via BioCyc Web Service

Queries the public BioCyc/MetaCyc xmlquery endpoint:
  https://websvc.biocyc.org/xmlquery?[x:x<-META^^Reactions,x^EC-Number="EC-<EC>"]

Caches every raw XML response in stages/00_modules/raw-data/metacyc_cache/ for
full offline reproducibility, then merges live MetaCyc verification alongside
the KEGG results from step03_ec_verification.tsv.

Uses Python standard library only.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CACHE_DIR = ROOT / "stages" / "00_modules" / "raw-data" / "metacyc_cache"
OUT_DIR = ROOT / "stages" / "00_modules" / "output"
ANALYSIS_DIR = ROOT / "stages" / "00_modules" / "analysis"

KEGG_TSV = OUT_DIR / "step03_ec_verification.tsv"
MERGED_TSV = OUT_DIR / "step03_ec_verification_kegg_metacyc.tsv"
AUDIT_TXT = ANALYSIS_DIR / "step03_metacyc_audit.txt"

BIOCYC_XMLQUERY = "https://websvc.biocyc.org/xmlquery?"


def fetch_metacyc_ec(ec: str, refresh: bool = False, delay: float = 0.6, timeout: int = 45, retries: int = 2) -> tuple[int, str, bool]:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    safe = ec.replace(".", "_")
    xml_path = CACHE_DIR / f"metacyc_ec_{safe}.xml"
    meta_path = CACHE_DIR / f"metacyc_ec_{safe}.xml.meta.json"

    if xml_path.exists() and meta_path.exists() and not refresh:
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        return meta["status"], xml_path.read_text(encoding="utf-8", errors="replace"), True

    query = f'[x:x<-META^^Reactions,x^EC-Number="EC-{ec}"]'
    url = f"{BIOCYC_XMLQUERY}query={urllib.parse.quote(query, safe='')}&detail=low"

    last_err = ""
    for attempt in range(retries + 1):
        time.sleep(delay * (attempt + 1))
        req = urllib.request.Request(url, headers={"User-Agent": "DIET-SynCom-Stage0-Step03/1.0"})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                status = resp.status
                body = resp.read().decode("iso-8859-1", errors="replace")
            xml_path.write_text(body, encoding="utf-8")
            meta_path.write_text(
                json.dumps(
                    {
                        "url": url,
                        "query": query,
                        "status": status,
                        "retrieved_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
                    },
                    indent=2,
                ),
                encoding="utf-8",
            )
            return status, body, False
        except urllib.error.HTTPError as e:
            status = e.code
            body = ""
            xml_path.write_text(body, encoding="utf-8")
            meta_path.write_text(
                json.dumps(
                    {
                        "url": url,
                        "query": query,
                        "status": status,
                        "retrieved_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
                    },
                    indent=2,
                ),
                encoding="utf-8",
            )
            return status, body, False
        except (urllib.error.URLError, TimeoutError, OSError) as e:
            last_err = str(e)

    # Record graceful timeout/network failure without crashing the batch
    print(f"  WARN: MetaCyc query failed for EC {ec} after {retries + 1} attempts: {last_err}", flush=True)
    return 0, "", False


def parse_metacyc_xml(xml_text: str) -> dict:
    if not xml_text.strip():
        return {"pgdb_version": "", "num_results": 0, "rxn_ids": [], "common_names": [], "status": "EMPTY_OR_ERROR"}
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError:
        return {"pgdb_version": "", "num_results": 0, "rxn_ids": [], "common_names": [], "status": "PARSE_ERROR"}

    pgdb = root.find("./metadata/PGDB")
    ver = pgdb.attrib.get("version", "") if pgdb is not None else ""
    nr_el = root.find("./metadata/num_results")
    num_results = int(nr_el.text.strip()) if (nr_el is not None and nr_el.text and nr_el.text.strip().isdigit()) else 0

    rxn_ids: list[str] = []
    common_names: list[str] = []
    for rxn in root.findall("./Reaction"):
        rid = rxn.attrib.get("ID", "")
        if rid:
            rxn_ids.append(rid)
        # Prefer reaction common-name, fall back to enzymatic-reaction common-name
        cn = rxn.find("./common-name")
        if cn is not None and cn.text:
            common_names.append(cn.text.strip())
        else:
            ecn = rxn.find("./enzymatic-reaction/Enzymatic-Reaction/common-name")
            if ecn is not None and ecn.text:
                common_names.append(ecn.text.strip())

    # Deduplicate preserving order
    common_names = list(dict.fromkeys(common_names))
    if num_results > 0:
        status = "FOUND_IN_METACYC"
    else:
        status = "NOT_FOUND_BY_EC"

    return {
        "pgdb_version": ver,
        "num_results": num_results,
        "rxn_ids": rxn_ids,
        "common_names": common_names,
        "status": status,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--refresh", action="store_true", help="Bypass cache and re-query BioCyc")
    args = ap.parse_args()

    with KEGG_TSV.open(encoding="utf-8") as fh:
        kegg_rows = list(csv.DictReader(fh, delimiter="\t"))

    # Query every unique raw_ec AND current_ec
    all_ecs = sorted({
        e
        for r in kegg_rows
        for e in (r["raw_ec"].split(";") + r["current_ec"].split(";"))
        if e
    })

    stats: Counter = Counter()
    parsed_by_ec: dict[str, dict] = {}
    pgdb_versions: set[str] = set()

    for ec in all_ecs:
        http_st, xml_text, from_cache = fetch_metacyc_ec(ec, refresh=args.refresh)
        stats["cache_hits" if from_cache else "live_queries"] += 1
        if http_st != 200:
            parsed_by_ec[ec] = {
                "pgdb_version": "",
                "num_results": 0,
                "rxn_ids": [],
                "common_names": [],
                "status": f"HTTP_{http_st}",
            }
            continue
        p = parse_metacyc_xml(xml_text)
        if p["pgdb_version"]:
            pgdb_versions.add(p["pgdb_version"])
        parsed_by_ec[ec] = p

    merged_rows: list[dict] = []
    agree_counts: Counter = Counter()
    edge_ecs = {"1.10.2.2", "7.1.1.8", "1.2.1.2", "1.17.1.9", "1.17.19", "1.2.99.2", "1.2.7.4", "1.2.99.5", "1.2.7.12", "1.2.99.6", "1.3.1.109"}

    for r in kegg_rows:
        curr_ecs = [e for e in r["current_ec"].split(";") if e]
        raw_ec = r["raw_ec"]
        mc_raw = parsed_by_ec.get(raw_ec, {})

        # Merge MetaCyc results for current_ec(s)
        mc_curr_rxns: list[str] = []
        mc_curr_names: list[str] = []
        mc_curr_count = 0
        for cec in curr_ecs:
            pc = parsed_by_ec.get(cec, {})
            mc_curr_count += pc.get("num_results", 0)
            mc_curr_rxns.extend(pc.get("rxn_ids", []))
            mc_curr_names.extend(pc.get("common_names", []))
        mc_curr_rxns = list(dict.fromkeys(mc_curr_rxns))
        mc_curr_names = list(dict.fromkeys(mc_curr_names))

        mc_status = "FOUND_BY_CURRENT_EC" if mc_curr_count > 0 else mc_raw.get("status", "NOT_FOUND_BY_EC")
        if r["verification_status"].startswith("VERIFIED_ACTIVE") and mc_curr_count > 0:
            agreement = "AGREE_ACTIVE"
        elif r["verification_status"] in {"TRANSFERRED_UPDATED", "TYPO_CORRECTED"} and mc_curr_count > 0:
            if mc_raw.get("num_results", 0) == 0:
                agreement = "AGREE_TRANSFER_OR_TYPO"
            else:
                agreement = "BOTH_OLD_AND_NEW_IN_METACYC"
        else:
            agreement = "CHECK_MANUALLY"
        agree_counts[agreement] += 1

        new_r = dict(r)
        new_r["metacyc_check"] = mc_status
        new_r["metacyc_raw_ec_hits"] = mc_raw.get("num_results", 0)
        new_r["metacyc_current_ec_hits"] = mc_curr_count
        new_r["metacyc_reaction_ids"] = ";".join(mc_curr_rxns[:8])
        new_r["metacyc_names"] = " | ".join(mc_curr_names[:3])
        new_r["kegg_metacyc_agreement"] = agreement
        merged_rows.append(new_r)

    fieldnames = list(merged_rows[0].keys())
    with MERGED_TSV.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(merged_rows)

    retrieved_utc = dt.datetime.now(dt.timezone.utc).isoformat()
    audit_lines = [
        "Stage 0 — Step 0.3 MetaCyc Cross-Check Audit",
        "============================================",
        f"Run timestamp (UTC):  {retrieved_utc}",
        f"MetaCyc PGDB version: {', '.join(sorted(pgdb_versions)) or 'unknown'}",
        f"Cache directory:      stages/00_modules/raw-data/metacyc_cache/",
        f"API stats:            live_queries={stats['live_queries']}, cache_hits={stats['cache_hits']}",
        f"Unique ECs queried:   {len(all_ecs)}",
        f"KEGG vs MetaCyc agreement counts: {dict(agree_counts)}",
        "",
        "Edge-case ECs (KEGG vs MetaCyc):",
    ]
    for mr in merged_rows:
        if mr["raw_ec"] in edge_ecs:
            audit_lines.append(
                f"  - raw={mr['raw_ec']} curr={mr['current_ec']} [{mr['verification_status']}] | "
                f"MetaCyc raw_hits={mr['metacyc_raw_ec_hits']} curr_hits={mr['metacyc_current_ec_hits']} "
                f"rxns={mr['metacyc_reaction_ids'] or 'none'} "
                f"names='{mr['metacyc_names']}' -> {mr['kegg_metacyc_agreement']}"
            )
    audit_lines += [
        "",
        "Status: Step 0.3 MetaCyc cross-check COMPLETE.",
        "",
    ]
    AUDIT_TXT.write_text("\n".join(audit_lines), encoding="utf-8")
    print("\n".join(audit_lines))


if __name__ == "__main__":
    main()
