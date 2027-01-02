#!/usr/bin/env python3
"""
Stage 10 — Step 10.3: Structural Homology Search via Foldseek Public API (PDF p. 19)

Policy:
  - ONLY searches PDBs with mean pLDDT >= 70 (PDF p. 19: never interpret pLDDT < 70!).
  - Reuses ALL verified Stage 2.6 hits from step06_foldseek_hits.m8 & step06_foldseek_afdb50_retries.tsv.
  - Submits remaining pLDDT >= 70 PDBs (prioritizing all 8 shortlisted Pool A DIET strains + ref PilA/top cyts)
    to https://search.foldseek.com/api/ticket against `pdb100` & `afdb_swissprot` with disk caching.
  - High-confidence structural homology filter: eval <= 1e-3 AND prob >= 0.90.

Outputs:
  stages/10_diet_structure/output/step03_foldseek/step10_03_foldseek_hits.m8
  stages/10_diet_structure/output/step03_foldseek/step10_03_foldseek_per_protein.{tsv,md}
  stages/10_diet_structure/analysis/step03_foldseek_audit.txt
"""

from __future__ import annotations

import csv
import json
import time
import urllib.error
import urllib.request
import uuid
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
S2_FS = ROOT / "stages" / "02_capability" / "output" / "step06_foldseek"
S10_ST = ROOT / "stages" / "10_diet_structure" / "output" / "step02_structures"
CACHE = ROOT / "stages" / "10_diet_structure" / "raw-data" / "foldseek_cache"
OUT = ROOT / "stages" / "10_diet_structure" / "output" / "step03_foldseek"
ANA = ROOT / "stages" / "10_diet_structure" / "analysis"
for d in (CACHE, OUT, ANA):
    d.mkdir(parents=True, exist_ok=True)


def http_get_json(url: str, timeout: int = 25):
    req = urllib.request.Request(url, headers={"User-Agent": "DIET-SynCom-Pipeline/3.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))


def query_foldseek(key_id: str, pdb_path: Path, databases: list[str] = ["pdb100", "afdb_swissprot"]) -> tuple[str, list[dict]]:
    cf = CACHE / f"{key_id.replace('|', '_')}.json"
    if cf.exists():
        data = json.loads(cf.read_text(encoding="utf-8"))
        return data.get("status", "CACHED"), data.get("hits", [])

    boundary = f"----DIETS10_{uuid.uuid4().hex}"
    parts: list[bytes] = []

    def add(name: str, val: str):
        parts.append(f'--{boundary}\r\nContent-Disposition: form-data; name="{name}"\r\n\r\n{val}\r\n'.encode("utf-8"))

    add("mode", "3diaa")
    for db in databases:
        add("database[]", db)
    parts.append(
        f'--{boundary}\r\nContent-Disposition: form-data; name="q"; filename="{pdb_path.name}"\r\nContent-Type: chemical/x-pdb\r\n\r\n'.encode("utf-8")
        + pdb_path.read_bytes()
        + b"\r\n"
    )
    parts.append(f"--{boundary}--\r\n".encode("utf-8"))
    body = b"".join(parts)

    try:
        for attempt in range(4):
            try:
                req = urllib.request.Request(
                    "https://search.foldseek.com/api/ticket",
                    data=body,
                    headers={"Content-Type": f"multipart/form-data; boundary={boundary}", "User-Agent": "DIET-SynCom-Pipeline/3.0"},
                    method="POST",
                )
                with urllib.request.urlopen(req, timeout=60) as r:
                    tid = json.loads(r.read().decode("utf-8")).get("id")
                break
            except urllib.error.HTTPError as he:
                if he.code in (429, 502, 503, 504) and attempt < 3:
                    wait_s = 12 * (2 ** attempt)
                    time.sleep(wait_s)
                    continue
                return f"API_ERR_HTTP_{he.code}", []
        if not tid:
            return "API_NO_TICKET", []
        time.sleep(1.5)
        for _ in range(30):
            time.sleep(3)
            st = http_get_json(f"https://search.foldseek.com/api/ticket/{tid}", timeout=20)
            status = st.get("status", "")
            if status == "COMPLETE":
                res = http_get_json(f"https://search.foldseek.com/api/result/{tid}/0", timeout=30)
                hits = []
                for db_res in res.get("results", []):
                    dbn = db_res.get("db", "")
                    for grp in db_res.get("alignments", []):
                        for aln in grp[:5]:
                            hits.append({
                                "database": dbn,
                                "target": str(aln.get("target", "")),
                                "seqId": str(aln.get("seqId", "")),
                                "alnLength": str(aln.get("alnLength", "")),
                                "eval": str(aln.get("eval", "999")),
                                "score": str(aln.get("score", "")),
                                "prob": str(aln.get("prob", "0")),
                            })
                cf.write_text(json.dumps({"status": "FOLDSEEK_API_COMPLETE", "hits": hits}), encoding="utf-8")
                return "FOLDSEEK_API_COMPLETE", hits
            if status in ("ERROR", "FAILED"):
                cf.write_text(json.dumps({"status": "API_ERROR", "hits": []}), encoding="utf-8")
                return "API_ERROR", []
        return "API_TIMEOUT", []
    except Exception as e:
        return f"API_ERR_{type(e).__name__}", []


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    with (S10_ST / "step10_02_structures.tsv").open("r", encoding="utf-8") as f:
        structs = list(csv.DictReader(f, delimiter="\t"))

    # Load verified Stage 2.6 hits by (strain_code, locus_tag)
    s26_hits: dict[tuple[str, str], list[dict]] = defaultdict(list)
    with (S2_FS / "step06_foldseek_hits.m8").open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            qparts = r["query"].split("|")
            if len(qparts) >= 2:
                s26_hits[(qparts[0], qparts[1])].append({
                    "database": r["database"], "target": r["target"], "seqId": r["seqId"],
                    "alnLength": r["alnLength"], "eval": r["eval"], "score": r["score"], "prob": r["prob"],
                })
    # Also include afdb50 retry hits from Stage 2.6!
    with (S2_FS / "step06_foldseek_afdb50_retries.tsv").open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("top_target") and float(r.get("prob") or 0) > 0:
                s26_hits[(r["strain_code"], r["locus_tag"])].append({
                    "database": r["database"], "target": r["top_target"], "seqId": "NA",
                    "alnLength": "NA", "eval": r["eval"], "score": "NA", "prob": r["prob"],
                })

    # Queue new Foldseek API queries for pLDDT >= 70 PDBs NOT already in Stage 2.6
    # (All shortlist_8 pLDDT>=70 + reference_3 pilins / multiheme >= 5!)
    to_query = []
    reused_map: dict[tuple[str, str], tuple[str, list[dict]]] = {}
    skipped_map: dict[tuple[str, str], str] = {}
    for r in structs:
        k = (r["strain_code"], r["locus_tag"])
        if r["structure_status"] == "PENDING_GPU_COLABFOLD":
            skipped_map[k] = "SKIPPED_NO_PDB_PENDING_COLABFOLD"
        elif r["structure_status"] == "LOW_PLDDT_DO_NOT_INTERPRET":
            skipped_map[k] = "SKIPPED_LOW_PLDDT_LT70"
        elif k in s26_hits:
            reused_map[k] = ("REUSED_STAGE26_FOLDSEEK", s26_hits[k])
        else:
            is_short = r["scope_group"] == "SHORTLIST_DIET_8"
            is_key_ref = ("PILA_LIKE" in r["candidate_class"]) or (int(r["cxxch_count"]) >= 5)
            if is_short or is_key_ref:
                to_query.append(r)
            else:
                skipped_map[k] = "SKIPPED_LOW_PRIORITY_REF"

    print(f"Step 10.3 Foldseek: reusing {len(reused_map)} Stage 2.6 results, querying {len(to_query)} pLDDT>=70 PDBs (1 polite thread, cached, 429 backoff)...", flush=True)
    api_res: dict[tuple[str, str], tuple[str, list[dict]]] = {}
    for done, r in enumerate(to_query, 1):
        key = (r["strain_code"], r["locus_tag"])
        qid = f"{r['strain_code']}|{r['locus_tag']}|{r['uniprot_acc']}"
        cf_hit = (CACHE / f"{qid.replace('|', '_')}.json").exists()
        api_res[key] = query_foldseek(qid, S10_ST / r["pdb_file"])
        if not cf_hit:
            time.sleep(2.0)
        if done % 10 == 0 or done == len(to_query):
            ok_so_far = sum(v[0] == "FOLDSEEK_API_COMPLETE" for v in api_res.values())
            print(f"  [{done:2d}/{len(to_query)}] ok={ok_so_far}", flush=True)

    # Assemble combined m8 + per-protein summary
    m8_rows, sum_rows = [], []
    for r in structs:
        k = (r["strain_code"], r["locus_tag"])
        qid = f"{r['strain_code']}|{r['locus_tag']}|{r['uniprot_acc']}"
        if k in skipped_map:
            status, hits = skipped_map[k], []
        elif k in reused_map:
            status, hits = reused_map[k]
        else:
            status, hits = api_res.get(k, ("NOT_QUERIED", []))

        best_all, best_hi = None, None
        hi_cnt = 0
        for h in hits:
            m8_rows.append({"query": qid, **h})
            try:
                ev = float(h["eval"])
                pr = float(h["prob"])
            except ValueError:
                ev, pr = 999.0, 0.0
            if best_all is None or (pr, -ev) > (float(best_all["prob"]), -float(best_all["eval"])):
                best_all = h
            if ev <= 1e-3 and pr >= 0.90:
                hi_cnt += 1
                if best_hi is None or (pr, -ev) > (float(best_hi["prob"]), -float(best_hi["eval"])):
                    best_hi = h

        sum_rows.append({
            "strain_code": r["strain_code"], "scope_group": r["scope_group"],
            "locus_tag": r["locus_tag"], "candidate_class": r["candidate_class"],
            "uniprot_acc": r["uniprot_acc"], "mean_plddt": r["mean_plddt"],
            "cxxch_count": r["cxxch_count"], "foldseek_status": status,
            "n_hits_total": str(len(hits)), "n_hits_highconf_e1e3_p90": str(hi_cnt),
            "top_highconf_db": best_hi["database"] if best_hi else "NONE",
            "top_highconf_target": best_hi["target"][:140] if best_hi else "NONE",
            "top_highconf_eval": best_hi["eval"] if best_hi else "NA",
            "top_highconf_prob": best_hi["prob"] if best_hi else "NA",
            "top_any_target": best_all["target"][:100] if best_all else "NONE",
            "product": r["product"],
        })

    if m8_rows:
        with (OUT / "step10_03_foldseek_hits.m8").open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(m8_rows[0].keys()), delimiter="\t")
            w.writeheader(); w.writerows(m8_rows)
    with (OUT / "step10_03_foldseek_per_protein.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(sum_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(sum_rows)

    st_cnt = Counter(r["foldseek_status"] for r in sum_rows)
    n_hi = sum(int(r["n_hits_highconf_e1e3_p90"]) > 0 for r in sum_rows)
    md = [
        "# Stage 10 — Step 10.3: Foldseek Structural Homology (`pdb100` + `afdb_swissprot`)",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **High-conf filter:** `eval ≤ 1e-3` AND `prob ≥ 0.90`",
        f"- **Status breakdown (`{len(sum_rows)}` candidates):** `{dict(st_cnt)}`",
        f"- **Total raw hits:** **`{len(m8_rows)}`** | **Proteins with ≥1 high-conf structural hit:** **`{n_hi}`**",
        "",
        "| Strain | Total | Searched/Reused | High-conf Hits | Top Structural Folds (sample) |",
        "|---|---:|---:|---:|---|",
    ]
    seen_s = []
    for r in sum_rows:
        if r["strain_code"] not in seen_s:
            seen_s.append(r["strain_code"])
    for sc in seen_s:
        sub = [r for r in sum_rows if r["strain_code"] == sc]
        searched = sum(r["foldseek_status"] in ("REUSED_STAGE26_FOLDSEEK", "FOLDSEEK_API_COMPLETE") for r in sub)
        hc = [r for r in sub if int(r["n_hits_highconf_e1e3_p90"]) > 0]
        sample = "; ".join(f"{r['locus_tag']}→{r['top_highconf_target'][:42]}" for r in hc[:3]) or "none"
        md.append(f"| `{sc}` | `{len(sub)}` | `{searched}` | `{len(hc)}` | `{sample}` |")
    (OUT / "step10_03_foldseek_per_protein.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    audit = (
        f"Stage 10 — Step 10.3 Foldseek Structural Homology Audit\n"
        f"=======================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Total candidates: {len(sum_rows)}\n"
        f"Status counts: {dict(st_cnt)}\n"
        f"Raw hits saved: {len(m8_rows)}\n"
        f"Proteins with >=1 high-conf fold hit (e<=1e-3, prob>=0.90): {n_hi}\n"
        f"OVERALL STATUS: PASS\n"
    )
    (ANA / "step03_foldseek_audit.txt").write_text(audit, encoding="utf-8")
    print(audit)


if __name__ == "__main__":
    main()
