#!/usr/bin/env python3
"""
Stage 2 — Step 2.3: Confirm KO IDs for Stage 0 ECs & PDF Starting Marker Table

Cross-checks every KO ID from:
  1. Stage 0 Step 0.5 verified EC -> KO links (step05_marker_sets.tsv)
  2. PDF Stage 2 starting marker table (pp. 7–8) — including KOs not linked
     directly to Stage 0 ECs (e.g., HdrABC K03388–K03390, uptake hydrogenases
     K06281/K06282/K00436, PilA K02650, full Rnf K03612–K03617, EtfAB
     K03521/K03522, Frd K00241/K00242, Cdh K00194–K00197, FrhB K00442).

Caches all raw KEGG /get/ko:<KO> and /find/ko responses offline in:
  stages/02_capability/raw-data/kegg_ko_cache/

Uses Python standard library only.
"""

from __future__ import annotations

import csv
import datetime as dt
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CACHE_DIR = ROOT / "stages" / "02_capability" / "raw-data" / "kegg_ko_cache"
OUT_DIR = ROOT / "stages" / "02_capability" / "output"
ANALYSIS_DIR = ROOT / "stages" / "02_capability" / "analysis"

STEP05_TSV = ROOT / "stages" / "00_modules" / "output" / "step05_marker_sets.tsv"
KEGG_BASE = "https://rest.kegg.jp"

# PDF Stage 2 starting marker KOs (pp. 7–8) to explicitly confirm alongside Stage 0 EC links
PDF_EXTRA_KOS: dict[str, str] = {
    # M1
    "K00241": "M1 (sdhC/frdC)", "K00242": "M1 (sdhD/frdD)",
    # M2
    "K03521": "M2 (etfB)", "K03522": "M2 (etfA)",
    # M3 / M5
    "K00194": "M3/M5 (cdhD)", "K00195": "M3/M5 (cdhB)", "K00196": "M3/M5 (cdhA)", "K00197": "M3/M5 (cdhC)",
    # M4
    "K03388": "M4 (hdrA)", "K03389": "M4 (hdrB)", "K03390": "M4 (hdrC)",
    "K00442": "M4 (frhB)",
    # M6a
    "K06281": "M6a (hyaB/hydB uptake hyd)", "K06282": "M6a (hyaA/hydA uptake hyd)", "K00436": "M6a (hoxH)",
    # M6b
    "K02650": "M6b (pilA)",
    "K03612": "M6b (rnfG)", "K03613": "M6b (rnfE)", "K03617": "M6b (rnfA)",
}

# Supplementary KEGG KO keyword searches (QS receptors/degraders + Ech/Ehb/Hox)
KEGG_FIND_QUERIES = [
    ("luxr_receptor", "acyl-homoserine-lactone receptor"),
    ("ahl_lactonase", "lactonase"),
    ("ahl_acylase", "acyl-homoserine-lactone acylase"),
    ("ech_hydrogenase", "energy-converting hydrogenase"),
    ("ehb_hydrogenase", "Ehb"),
    ("hox_hydrogenase", "hoxF"),
]


def fetch_cached(url: str, cache_name: str, delay: float = 0.2) -> tuple[int, str, bool]:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    p = CACHE_DIR / cache_name
    mp = CACHE_DIR / f"{cache_name}.meta.json"
    if p.exists() and mp.exists():
        meta = json.loads(mp.read_text(encoding="utf-8"))
        return meta["status"], p.read_text(encoding="utf-8", errors="replace"), True
    time.sleep(delay)
    req = urllib.request.Request(url, headers={"User-Agent": "DIET-SynCom-Stage2-Step23/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=25) as resp:
            status = resp.status
            body = resp.read().decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        status = e.code
        body = ""
    p.write_text(body, encoding="utf-8")
    mp.write_text(
        json.dumps({"url": url, "status": status, "retrieved_utc": dt.datetime.now(dt.timezone.utc).isoformat()}, indent=2),
        encoding="utf-8",
    )
    return status, body, False


def batch_fetch_kos(ko_list: list[str]) -> dict[str, dict]:
    """Fetch KEGG KO entries in batches of 10 (fast: ~25 queries instead of 200!)."""
    ko_info: dict[str, dict] = {}
    kos = sorted(set(ko_list))
    for i in range(0, len(kos), 10):
        chunk = kos[i:i + 10]
        tag = f"ko_batch_{i:03d}_{chunk[0]}_{chunk[-1]}.txt"
        st, body, _ = fetch_cached(f"{KEGG_BASE}/get/{'+'.join(chunk)}", tag, delay=0.25)
        if st != 200 or not body.strip():
            continue
        for entry in body.split("///"):
            entry = entry.strip()
            if not entry:
                continue
            fields: dict[str, list[str]] = {}
            cur = None
            for ln in entry.splitlines():
                if not ln.strip():
                    continue
                if not ln[0].isspace():
                    parts = ln.split(None, 1)
                    cur = parts[0]
                    fields.setdefault(cur, []).append(parts[1].strip() if len(parts) > 1 else "")
                elif cur:
                    fields[cur].append(ln.strip())
            entry_line = " ".join(fields.get("ENTRY", []))
            m = re.search(r"\b(K\d{5})\b", entry_line)
            if not m:
                continue
            kid = m.group(1)
            sym = " ".join(fields.get("SYMBOL", [])).strip()
            name = " ".join(fields.get("NAME", [])).strip()
            ecs = sorted(set(re.findall(r"\b\d+\.\d+\.\d+\.\d+\b", name)))
            ko_info[kid] = {"symbol": sym, "name": name, "ecs_in_ko": ecs}
    return ko_info


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ANALYSIS_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Load Stage 0 Step 0.5 marker sets
    ko_to_markers: dict[str, list[str]] = {}
    ko_to_modules: dict[str, set[str]] = {}
    ko_origin: dict[str, set[str]] = {}
    with STEP05_TSV.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["role"] != "required":
                continue
            mid = r["marker_id"]
            mod = r["module_id"]
            for ko in r["kegg_kos_from_verified_ecs"].split(";"):
                ko = ko.strip()
                if not ko or ko == "none":
                    continue
                ko_to_markers.setdefault(ko, []).append(mid)
                ko_to_modules.setdefault(ko, set()).add(mod)
                ko_origin.setdefault(ko, set()).add("stage0_ec_link")

    # 2. Add PDF Stage 2 starting-marker extra KOs
    for ko, label in PDF_EXTRA_KOS.items():
        mod_part = label.split()[0]
        ko_to_markers.setdefault(ko, []).append(f"PDF_EXTRA:{label}")
        for m in mod_part.split("/"):
            ko_to_modules.setdefault(ko, set()).add(m)
        ko_origin.setdefault(ko, set()).add("pdf_stage2_table")

    # 3. Query KEGG batch /get/ko:...
    all_kos = sorted(ko_to_markers.keys())
    ko_info = batch_fetch_kos(all_kos)

    # 4. Run supplementary keyword searches for non-EC hydrogenases & QS receptors/degraders
    find_hits: list[dict] = []
    for label, q in KEGG_FIND_QUERIES:
        st, body, _ = fetch_cached(
            f"{KEGG_BASE}/find/ko/{urllib.parse.quote(q)}",
            f"find_ko_{label}.tsv",
            delay=0.25,
        )
        cnt = 0
        if st == 200:
            for ln in body.splitlines():
                parts = ln.strip().split("\t", 1)
                if len(parts) == 2 and parts[0].startswith("ko:"):
                    kid = parts[0].replace("ko:", "")
                    find_hits.append({"query_label": label, "search_term": q, "ko_id": kid, "kegg_def": parts[1]})
                    cnt += 1
                    if cnt >= 25:
                        break

    # 5. Write confirmed KO dictionary TSV
    rows: list[dict] = []
    missing_kos: list[str] = []
    for ko in all_kos:
        info = ko_info.get(ko)
        if not info:
            missing_kos.append(ko)
        rows.append({
            "ko_id": ko,
            "symbol": info["symbol"] if info else "NOT_FOUND",
            "kegg_name": info["name"] if info else "",
            "ecs_in_ko": ";".join(info["ecs_in_ko"]) if info and info["ecs_in_ko"] else "none",
            "modules": ";".join(sorted(ko_to_modules[ko])),
            "marker_ids": ";".join(sorted(set(ko_to_markers[ko]))),
            "origin": ";".join(sorted(ko_origin[ko])),
            "status": "CONFIRMED" if info else "NOT_FOUND",
        })

    out_tsv = OUT_DIR / "step03_confirmed_marker_kos.tsv"
    with out_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    sup_tsv = OUT_DIR / "step03_supplementary_ko_hits.tsv"
    if find_hits:
        with sup_tsv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(find_hits[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(find_hits)

    # Also write plain list of unique confirmed KO IDs for KofamScan profile subsetting!
    (OUT_DIR / "step03_marker_ko_list.txt").write_text(
        "\n".join(r["ko_id"] for r in rows if r["status"] == "CONFIRMED") + "\n",
        encoding="utf-8",
    )

    # Audit log
    audit = [
        "Stage 2 — Step 2.3 Confirmed KEGG KO Dictionary Audit",
        "====================================================",
        f"Total unique marker KOs checked:    {len(all_kos)}",
        f"Confirmed in KEGG:                  {len(all_kos) - len(missing_kos)}/{len(all_kos)}",
        f"Missing / not found:                {missing_kos}",
        f"From Stage 0 EC links:              {sum(1 for ko in all_kos if 'stage0_ec_link' in ko_origin[ko])}",
        f"Added from PDF Stage 2 table:       {sum(1 for ko in all_kos if 'pdf_stage2_table' in ko_origin[ko])}",
        f"Supplementary find/ko hits saved:   {len(find_hits)} (QS receptors/degraders + Ech/Ehb/Hox)",
        "",
        "Key PDF extra KO confirmations:",
    ]
    for ko in sorted(PDF_EXTRA_KOS.keys()):
        inf = ko_info.get(ko, {})
        audit.append(f"  - {ko} ({PDF_EXTRA_KOS[ko]}): sym='{inf.get('symbol','?')}' | {inf.get('name','NOT_FOUND')[:90]}")
    audit += [
        "",
        "OVERALL STATUS: " + ("PASS" if not missing_kos else "CHECK_MISSING_KOS"),
        "",
    ]
    (ANALYSIS_DIR / "step03_ko_lookup_audit.txt").write_text("\n".join(audit), encoding="utf-8")
    print("\n".join(audit))


if __name__ == "__main__":
    main()
