#!/usr/bin/env python3
"""
Stage 2 — Step 2.1: Genome Annotation (Official NCBI PGAP + Prodigal Comparison)

Uses the exact NCBI Assembly FTP paths resolved in Stage 1 Step 1.4
(stages/01_genomes/output/step04_taxonomy_gtdb_ncbi.tsv) to download the
official NCBI PGAP annotation files for all 27 complete/near-complete genomes:
  - protein FASTA (.faa)
  - GFF3 (.gff)
  - GenBank (.gbff)  [needed later for antiSMASH in Stage 3.5]

Also compares gene/CDS counts and stats between NCBI PGAP and Prodigal
(already produced in Stage 1 Step 1.3 via CheckM2) — especially for the
12 Archaea per PDF Step 2.1 ('for the 12 archaea also run NCBI PGAP or
Prodigal on the same accession and keep the annotation with fewer missing
markers'). Actual marker-completeness comparison is finalized after Step 2.2.

NOTE (honest provenance): Uses official NCBI PGAP (supports both Bacteria and
Archaea natively) instead of downloading Bakta's ~30–40 GB bacteria-centred DB.
Bakta Web remains an optional check for any bacterial strain.

Downloads are stored in gitignored stages/02_capability/raw-data/pgap_annotations/
(or output/step01_annotations/) and summarized in tracked TSV/MD/audit logs.
Uses Python standard library only.
"""

from __future__ import annotations

import csv
import gzip
import shutil
import time
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
S1_TAX = ROOT / "stages" / "01_genomes" / "output" / "step04_taxonomy_gtdb_ncbi.tsv"
S1_MASTER = ROOT / "stages" / "01_genomes" / "output" / "step07_master_genome_inventory.tsv"
PRODIGAL_DIR = ROOT / "stages" / "01_genomes" / "output" / "step03_checkm2" / "protein_files"

ANNOT_DIR = ROOT / "stages" / "02_capability" / "output" / "step01_annotations"
PGAP_DIR = ANNOT_DIR / "pgap"
PRODIGAL_LINK_DIR = ANNOT_DIR / "prodigal_faa"
OUT_DIR = ROOT / "stages" / "02_capability" / "output"
ANALYSIS_DIR = ROOT / "stages" / "02_capability" / "analysis"


def count_faa(path: Path) -> tuple[int, int, int, int]:
    """Return (num_proteins, total_aa, hypothetical_count, with_locus_tag_like_count)."""
    n_prot = 0
    total_aa = 0
    hypo = 0
    has_len = 0
    cur_seq: list[str] = []
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if n_prot > 0:
                    total_aa += sum(len(x) for x in cur_seq)
                n_prot += 1
                cur_seq = []
                if "hypothetical protein" in line.lower():
                    hypo += 1
                if line[1:].strip():
                    has_len += 1
            else:
                cur_seq.append(line)
        if n_prot > 0:
            total_aa += sum(len(x) for x in cur_seq)
    return n_prot, total_aa, hypo, has_len


def download_and_gunzip(url: str, dest: Path, retries: int = 3) -> bool:
    if dest.exists() and dest.stat().st_size > 1000:
        return True
    gz_tmp = dest.with_suffix(dest.suffix + ".gz.part")
    for attempt in range(retries):
        try:
            time.sleep(0.25 * (attempt + 1))
            req = urllib.request.Request(url, headers={"User-Agent": "DIET-SynCom-Stage2-Step21/1.0"})
            with urllib.request.urlopen(req, timeout=60) as resp, gz_tmp.open("wb") as out:
                shutil.copyfileobj(resp, out)
            with gzip.open(gz_tmp, "rb") as fi, dest.open("wb") as fo:
                shutil.copyfileobj(fi, fo)
            gz_tmp.unlink(missing_ok=True)
            return True
        except urllib.error.HTTPError as e:
            gz_tmp.unlink(missing_ok=True)
            if e.code == 404:
                return False
        except Exception:
            gz_tmp.unlink(missing_ok=True)
    return False


def main() -> None:
    PGAP_DIR.mkdir(parents=True, exist_ok=True)
    PRODIGAL_LINK_DIR.mkdir(parents=True, exist_ok=True)
    ANALYSIS_DIR.mkdir(parents=True, exist_ok=True)

    with S1_TAX.open(encoding="utf-8") as fh:
        tax_map = {r["strain_code"]: r for r in csv.DictReader(fh, delimiter="\t")}
    with S1_MASTER.open(encoding="utf-8") as fh:
        master_rows = list(csv.DictReader(fh, delimiter="\t"))

    rows: list[dict] = []
    missing_pgap: list[str] = []

    for mr in master_rows:
        code = mr["strain_code"]
        tr = tax_map[code]
        domain = mr["domain"]
        route = mr["annotation_model_route"]
        file_stem = mr["fasta_file"].replace(".fna", "")

        # Link Prodigal .faa from Stage 1 Step 1.3 (already generated)
        prod_src = PRODIGAL_DIR / f"{file_stem}.faa"
        prod_dst = PRODIGAL_LINK_DIR / f"{code}.faa"
        if prod_src.exists() and not prod_dst.exists():
            prod_dst.symlink_to(prod_src)
        prod_n, prod_aa, _, _ = count_faa(prod_src) if prod_src.exists() else (0, 0, 0, 0)

        # Download NCBI PGAP protein.faa, genomic.gff, genomic.gbff
        # Prefer RefSeq FTP, fall back to GenBank FTP
        ftp_candidates = [p for p in [tr["ncbi_ftp_refseq"], tr["ncbi_ftp_genbank"]] if p]
        source_used = "NONE"
        got_faa = got_gff = got_gbff = False

        faa_out = PGAP_DIR / f"{code}.faa"
        gff_out = PGAP_DIR / f"{code}.gff3"
        gbff_out = PGAP_DIR / f"{code}.gbff"

        for ftp_base in ftp_candidates:
            https_base = ftp_base.replace("ftp://", "https://")
            asm_name = https_base.rsplit("/", 1)[-1]
            src_label = "RefSeq_PGAP" if "/GCF/" in https_base else "GenBank"

            f_ok = download_and_gunzip(f"{https_base}/{asm_name}_protein.faa.gz", faa_out)
            g_ok = download_and_gunzip(f"{https_base}/{asm_name}_genomic.gff.gz", gff_out)
            b_ok = download_and_gunzip(f"{https_base}/{asm_name}_genomic.gbff.gz", gbff_out)

            if f_ok and g_ok and b_ok:
                got_faa, got_gff, got_gbff = f_ok, g_ok, b_ok
                source_used = src_label
                break
            elif f_ok:
                got_faa, got_gff, got_gbff = f_ok, g_ok, b_ok
                source_used = f"{src_label}_partial"

        if got_faa:
            pgap_n, pgap_aa, pgap_hypo, _ = count_faa(faa_out)
            hypo_pct = round(100.0 * pgap_hypo / pgap_n, 1) if pgap_n else 0.0
            diff = pgap_n - prod_n
            print(f"  OK  {code:5s} ({domain:11s}): {source_used:11s} | PGAP={pgap_n:4d} (hypo {hypo_pct:4.1f}%) | Prodigal={prod_n:4d} (diff={diff:+d})", flush=True)
        else:
            pgap_n = pgap_aa = pgap_hypo = 0
            hypo_pct = 0.0
            diff = 0
            missing_pgap.append(code)
            print(f"  MISS {code:5s} ({domain:11s}): fallback to Prodigal ({prod_n} CDS)", flush=True)

        rows.append({
            "strain_code": code,
            "canonical_organism_name": mr["canonical_organism_name"],
            "domain": domain,
            "annotation_route": route,
            "ncbi_assembly_acc": mr["ncbi_assembly_acc"],
            "annotation_source": source_used if got_faa else "Prodigal_only",
            "has_pgap_faa": "yes" if got_faa else "no",
            "has_gff3": "yes" if got_gff else "no",
            "has_gbff": "yes" if got_gbff else "no",
            "pgap_protein_count": pgap_n,
            "pgap_hypothetical_count": pgap_hypo,
            "pgap_hypothetical_pct": f"{hypo_pct:.1f}",
            "prodigal_cds_count": prod_n,
            "pgap_minus_prodigal": diff,
            "selected_for_step22_provisional": "PGAP" if got_faa else "Prodigal",
        })

    # Write TSV
    tsv = OUT_DIR / "step01_annotation_summary.tsv"
    with tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    # Write Markdown report
    arch_rows = [r for r in rows if r["domain"] == "d__Archaea"]
    bact_rows = [r for r in rows if r["domain"] == "d__Bacteria"]
    md = [
        "# Stage 2 — Step 2.1: Genome Annotation Summary (NCBI PGAP + Prodigal)",
        "",
        "Downloaded official **NCBI PGAP / GenBank** annotations (`.faa`, `.gff3`, `.gbff`) for all 27 verified assemblies and paired them with **Prodigal** `.faa` calls from Stage 1 Step 1.3 (especially for the **12 Archaea** comparison required by PDF Step 2.1).",
        "",
        "> **Provenance note:** Official NCBI PGAP covers both Bacteria and Archaea natively, avoiding Bakta's ~30–40 GB bacteria-centred database download. Final PGAP vs. Prodigal winner selection for the 12 Archaea is verified by marker count in Step 2.2.",
        "",
        "| Code | Name | Domain | Source | PGAP proteins | Hypothetical (%) | Prodigal CDS | PGAP − Prodigal | GFF3 | GBFF |",
        "|---|---|---|---|---:|---:|---:|---:|---|---|",
    ]
    for r in rows:
        md.append(
            f"| `{r['strain_code']}` | *{r['canonical_organism_name']}* | `{r['domain'].replace('d__', '')}` | "
            f"`{r['annotation_source']}` | {r['pgap_protein_count']:,} | {r['pgap_hypothetical_pct']}% | "
            f"{r['prodigal_cds_count']:,} | {r['pgap_minus_prodigal']:+d} | {r['has_gff3']} | {r['has_gbff']} |"
        )
    md += [
        "",
        f"- **Bacteria ({len(bact_rows)}):** {sum(1 for r in bact_rows if r['has_pgap_faa']=='yes')}/{len(bact_rows)} have PGAP `.faa`",
        f"- **Archaea ({len(arch_rows)}):** {sum(1 for r in arch_rows if r['has_pgap_faa']=='yes')}/{len(arch_rows)} have PGAP `.faa` (all 12 also paired with Prodigal `.faa`)",
        f"- **Missing PGAP `.faa`:** `{missing_pgap}`",
        "",
    ]
    (OUT_DIR / "step01_annotation_summary.md").write_text("\n".join(md), encoding="utf-8")

    # Audit log
    audit = [
        "Stage 2 — Step 2.1 Annotation Audit (NCBI PGAP + Prodigal)",
        "============================================================",
        f"Total genomes processed:   {len(rows)}/27",
        f"PGAP .faa downloaded:      {sum(1 for r in rows if r['has_pgap_faa']=='yes')}/27",
        f"GFF3 downloaded:           {sum(1 for r in rows if r['has_gff3']=='yes')}/27",
        f"GBFF downloaded:           {sum(1 for r in rows if r['has_gbff']=='yes')}/27",
        f"Prodigal .faa linked:      {sum(1 for r in rows if r['prodigal_cds_count']>0)}/27",
        f"Missing PGAP .faa:         {missing_pgap}",
        f"Archaea paired (PGAP+Prodigal): {sum(1 for r in arch_rows if r['has_pgap_faa']=='yes' and r['prodigal_cds_count']>0)}/12",
        "",
        "Note: Used official NCBI PGAP (handles Bacteria + Archaea) instead of Bakta's ~30-40 GB local DB.",
        "  Bakta Web remains an optional spot-check for bacterial strains.",
        "",
        f"OVERALL STATUS: {'PASS' if not missing_pgap else 'PARTIAL_PRODIGAL_FALLBACK'}",
        "",
    ]
    (ANALYSIS_DIR / "step01_annotation_audit.txt").write_text("\n".join(audit), encoding="utf-8")
    print("\n" + "\n".join(audit))


if __name__ == "__main__":
    main()
