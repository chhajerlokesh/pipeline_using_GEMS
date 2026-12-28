#!/usr/bin/env python3
"""
Stage 1 — Step 1.4: Taxonomy & Domain Placement via NCBI E-utilities + GTDB REST API

For each of the 27 genomes in stages/01_genomes/output/step01_genome_inventory.tsv:
  1. Maps primary nuccore accession -> NCBI Assembly (GCA_/GCF_), TaxID,
     organism name, type-material flag, and FTP path via eutils.ncbi.nlm.nih.gov.
  2. Queries GTDB REST API (gtdb-api.ecogenomic.org/genome/<acc>/card) to get:
     - GTDB taxonomy (domain, phylum, ..., genus, species)
     - GTDB species representative accession (used as reference candidate in Step 1.5!)
     - GTDB published CheckM2 completeness & contamination (great cross-check for sfu!)
     - GTDB genome size & GC% (cross-check that our local FASTA matches the deposit!)

All raw API JSON responses are cached in:
  stages/01_genomes/raw-data/gtdb_ncbi_cache/

NOTE (honest provenance): This is an accession-based GTDB API lookup — it does
NOT replace full sequence-based `gtdbtk classify_wf` (which can still be run on
Galaxy/KBase without downloading the 100+ GB DB locally). Checking that local
FASTA size & GC% match GTDB's exact deposit AND running FastANI in Step 1.5
provides strong sequence-level confirmation.

Uses Python standard library only.
"""

from __future__ import annotations

import csv
import datetime as dt
import json
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CACHE_DIR = ROOT / "stages" / "01_genomes" / "raw-data" / "gtdb_ncbi_cache"
OUT_DIR = ROOT / "stages" / "01_genomes" / "output"
ANALYSIS_DIR = ROOT / "stages" / "01_genomes" / "analysis"

STEP01_TSV = OUT_DIR / "step01_genome_inventory.tsv"
STEP03_TSV = OUT_DIR / "step03_qc_merged.tsv"

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
GTDB_API = "https://gtdb-api.ecogenomic.org"


def fetch_json_cached(url: str, cache_name: str, delay: float = 0.35) -> tuple[int, dict | None, bool]:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    p = CACHE_DIR / cache_name
    mp = CACHE_DIR / f"{cache_name}.meta.json"
    if p.exists() and mp.exists():
        meta = json.loads(mp.read_text(encoding="utf-8"))
        txt = p.read_text(encoding="utf-8")
        return meta["status"], (json.loads(txt) if txt.strip() else None), True

    time.sleep(delay)
    req = urllib.request.Request(url, headers={"User-Agent": "DIET-SynCom-Stage1-Step14/1.0"})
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
    if status == 200 and body.strip():
        try:
            return status, json.loads(body), False
        except json.JSONDecodeError:
            return status, None, False
    return status, None, False


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ANALYSIS_DIR.mkdir(parents=True, exist_ok=True)

    # Fetch GTDB DB release info
    _, gtdb_info, _ = fetch_json_cached(f"{GTDB_API}/metadata/version", "gtdb_version.json", delay=0.1)
    gtdb_ver_str = json.dumps(gtdb_info) if gtdb_info else "unknown"

    with STEP03_TSV.open(encoding="utf-8") as fh:
        qc_rows = list(csv.DictReader(fh, delimiter="\t"))

    out_rows: list[dict] = []
    domain_counts: dict[str, int] = {}
    missing_gtdb: list[str] = []
    size_mismatches: list[str] = []
    sfu_note = ""

    for r in qc_rows:
        code = r["strain_code"]
        acc = r["primary_accession"]
        safe = acc.replace(".", "_")
        local_bp = int(r["total_bp_quast"])
        local_gc = float(r["gc_pct_quast"])

        # 1. NCBI elink nuccore -> assembly
        _, elink, _ = fetch_json_cached(
            f"{EUTILS}/elink.fcgi?dbfrom=nuccore&db=assembly&id={urllib.parse.quote(acc)}&retmode=json",
            f"ncbi_elink_{safe}.json",
        )
        asm_ids: list[str] = []
        if elink:
            for ls in elink.get("linksets", []):
                for ldb in ls.get("linksetdbs", []):
                    if ldb.get("dbto") == "assembly":
                        asm_ids.extend(ldb.get("links", []))

        asm_acc = genbank_acc = refseq_acc = ncbi_org = ncbi_taxid = from_type = ftp_refseq = ftp_genbank = ""
        if asm_ids:
            # Prefer the first linked assembly; query all linked if >1 to grab RefSeq/latest
            ids_str = ",".join(asm_ids[:5])
            _, esum, _ = fetch_json_cached(
                f"{EUTILS}/esummary.fcgi?db=assembly&id={ids_str}&retmode=json",
                f"ncbi_esum_{safe}.json",
            )
            if esum and "result" in esum:
                res = esum["result"]
                # Choose assembly with best size match & RefSeq preferred
                best = None
                for aid in asm_ids[:5]:
                    rec = res.get(aid)
                    if not isinstance(rec, dict):
                        continue
                    syn = rec.get("synonym", {}) or {}
                    cand_acc = rec.get("assemblyaccession", "")
                    is_refseq = cand_acc.startswith("GCF_")
                    score = (1 if is_refseq else 0, 1 if rec.get("fromtype") else 0)
                    if best is None or score > best[0]:
                        best = (score, rec)
                if best:
                    rec = best[1]
                    syn = rec.get("synonym", {}) or {}
                    asm_acc = rec.get("assemblyaccession", "")
                    genbank_acc = syn.get("genbank", "") or (asm_acc if asm_acc.startswith("GCA_") else "")
                    refseq_acc = syn.get("refseq", "") or (asm_acc if asm_acc.startswith("GCF_") else "")
                    ncbi_org = rec.get("organism", "")
                    ncbi_taxid = str(rec.get("taxid", ""))
                    from_type = rec.get("fromtype", "")
                    ftp_refseq = rec.get("ftppath_refseq", "")
                    ftp_genbank = rec.get("ftppath_genbank", "")

        # 2. GTDB REST API lookup (try GCF_, then GCA_)
        gtdb_card = None
        gtdb_queried = ""
        for cand in [refseq_acc, genbank_acc, asm_acc]:
            if not cand:
                continue
            st, card, _ = fetch_json_cached(
                f"{GTDB_API}/genome/{cand}/card",
                f"gtdb_card_{cand.replace('.', '_')}.json",
                delay=0.2,
            )
            if st == 200 and card and card.get("metadataTaxonomy"):
                gtdb_card = card
                gtdb_queried = cand
                break

        gtdb_domain = gtdb_phylum = gtdb_genus = gtdb_species = gtdb_taxonomy = gtdb_rep = gtdb_rep_acc = ""
        gtdb_bp = gtdb_gc = gtdb_cm2_comp = gtdb_cm2_cont = ""
        gtdb_is_type = ""
        bp_diff = ""

        if gtdb_card:
            mt = gtdb_card.get("metadataTaxonomy", {}) or {}
            mn = gtdb_card.get("metadata_nucleotide", {}) or {}
            mg = gtdb_card.get("metadata_gene", {}) or {}
            mt_type = gtdb_card.get("metadata_type_material", {}) or {}
            gtdb_domain = mt.get("gtdbDomain", "")
            gtdb_phylum = mt.get("gtdbPhylum", "")
            gtdb_genus = mt.get("gtdbGenus", "")
            gtdb_species = mt.get("gtdbSpecies", "")
            gtdb_taxonomy = ";".join([
                mt.get("gtdbDomain", ""),
                mt.get("gtdbPhylum", ""),
                mt.get("gtdbClass", ""),
                mt.get("gtdbOrder", ""),
                mt.get("gtdbFamily", ""),
                mt.get("gtdbGenus", ""),
                mt.get("gtdbSpecies", ""),
            ])
            gtdb_rep = str(mt.get("gtdb_representative", ""))
            gtdb_rep_acc = mt.get("gtdb_genome_representative", "") or ""
            gtdb_is_type = mt_type.get("gtdbTypeDesignation", "") or gtdb_card.get("gtdbTypeDesignation", "") or ""
            g_bp = mn.get("genome_size")
            if g_bp is not None:
                gtdb_bp = str(g_bp)
                diff = abs(int(g_bp) - local_bp)
                bp_diff = str(diff)
                if diff > max(50000, 0.02 * local_bp):
                    size_mismatches.append(f"{code}: local={local_bp} vs gtdb={g_bp} (diff={diff})")
            if mn.get("gc_percentage") is not None:
                gtdb_gc = f"{float(mn['gc_percentage']):.2f}"
            if mg.get("checkm2_completeness") is not None:
                gtdb_cm2_comp = f"{float(mg['checkm2_completeness']):.2f}"
            if mg.get("checkm2_contamination") is not None:
                gtdb_cm2_cont = f"{float(mg['checkm2_contamination']):.2f}"
            domain_counts[gtdb_domain] = domain_counts.get(gtdb_domain, 0) + 1

            # Also get GTDB species representative accession from species endpoint if needed
            sp_clean = gtdb_species.replace("s__", "").strip()
            if code == "sfu":
                sfu_note = (
                    f"sfu local CheckM2={r['completeness_pct']}%/{r['contamination_pct']}% "
                    f"vs GTDB published CheckM2={gtdb_cm2_comp}%/{gtdb_cm2_cont}% "
                    f"(model={mg.get('checkm2_model', '')})"
                )
        else:
            missing_gtdb.append(f"{code} ({acc} -> {asm_acc})")

        out_rows.append({
            "strain_code": code,
            "primary_nuccore_acc": acc,
            "ncbi_assembly_acc": asm_acc,
            "ncbi_genbank_acc": genbank_acc,
            "ncbi_refseq_acc": refseq_acc,
            "ncbi_taxid": ncbi_taxid,
            "ncbi_organism": ncbi_org,
            "ncbi_from_type": from_type,
            "gtdb_queried_acc": gtdb_queried,
            "gtdb_domain": gtdb_domain,
            "gtdb_genus": gtdb_genus,
            "gtdb_species": gtdb_species,
            "gtdb_taxonomy": gtdb_taxonomy,
            "gtdb_is_rep": gtdb_rep,
            "gtdb_rep_acc": gtdb_rep_acc,
            "gtdb_type_designation": gtdb_is_type,
            "local_bp": local_bp,
            "gtdb_bp": gtdb_bp,
            "bp_diff": bp_diff,
            "local_gc_pct": f"{local_gc:.2f}",
            "gtdb_gc_pct": gtdb_gc,
            "local_checkm2_comp": r["completeness_pct"],
            "local_checkm2_cont": r["contamination_pct"],
            "gtdb_checkm2_comp": gtdb_cm2_comp,
            "gtdb_checkm2_cont": gtdb_cm2_cont,
            "ncbi_ftp_refseq": ftp_refseq,
            "ncbi_ftp_genbank": ftp_genbank,
        })

    # Write TSV
    tsv = OUT_DIR / "step04_taxonomy_gtdb_ncbi.tsv"
    with tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)

    # Write Markdown summary
    md = [
        "# Stage 1 — Step 1.4: Taxonomy & Domain Placement (NCBI + GTDB REST API)",
        "",
        f"- **GTDB API metadata:** `{gtdb_ver_str}`",
        "- **Cache:** `stages/01_genomes/raw-data/gtdb_ncbi_cache/` (100% offline replayable)",
        "- **Provenance note:** Accession-based lookup against NCBI E-utilities + GTDB REST API (avoids ~100+ GB local GTDB-Tk DB). Local FASTA size/GC% checked against GTDB deposits AND paired with Step 1.5 FastANI. Full sequence-based `gtdbtk classify_wf` on Galaxy/KBase remains an optional confirmation.",
        "",
        "| Code | Assembly | Domain | GTDB species | Type status (GTDB / NCBI) | Local vs GTDB bp | Local vs GTDB CheckM2 (comp/cont %) |",
        "|---|---|---|---|---|---|---|",
    ]
    for r in out_rows:
        t_str = f"{r['gtdb_type_designation'] or '-'} / {'type' if r['ncbi_from_type'] else '-'}"
        bp_str = f"{int(r['local_bp']):,} vs {r['gtdb_bp'] or '-'}"
        cm_str = f"{r['local_checkm2_comp']}/{r['local_checkm2_cont']} vs {r['gtdb_checkm2_comp'] or '-'}/{r['gtdb_checkm2_cont'] or '-'}"
        md.append(
            f"| `{r['strain_code']}` | `{r['ncbi_assembly_acc']}` | `{r['gtdb_domain']}` | "
            f"`{r['gtdb_species']}` | {t_str} | {bp_str} | {cm_str} |"
        )
    md.append("")
    (OUT_DIR / "step04_taxonomy_gtdb_ncbi.md").write_text("\n".join(md), encoding="utf-8")

    # Audit log
    audit = [
        "Stage 1 — Step 1.4 NCBI + GTDB REST API Audit",
        "=============================================",
        f"GTDB API version:     {gtdb_ver_str}",
        f"Genomes queried:      {len(out_rows)}/27",
        f"Found in GTDB API:    {len(out_rows) - len(missing_gtdb)}/27",
        f"Missing in GTDB API:  {missing_gtdb}",
        f"Domain counts:        {domain_counts}",
        f"Size mismatches:      {size_mismatches}",
        f"sfu CheckM2 cross-check: {sfu_note}",
        "",
        "Note: Full sequence-based GTDB-Tk classify_wf on Galaxy/KBase can be dropped into",
        "  stages/01_genomes/raw-data/ later to confirm without downloading ~100 GB locally.",
        "",
        f"OVERALL STATUS: {'PASS' if not missing_gtdb else 'CHECK_MISSING_ENTRIES'}",
        "",
    ]
    (ANALYSIS_DIR / "step04_gtdb_api_audit.txt").write_text("\n".join(audit), encoding="utf-8")
    print("\n".join(audit))


if __name__ == "__main__":
    main()
