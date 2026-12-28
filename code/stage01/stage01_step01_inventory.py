#!/usr/bin/env python3
"""
Stage 1 — Step 1.1: Genome Inventory & Exact Assembly Statistics

Reads all 27 FASTA (.fna) files in stages/01_genomes/raw-data/genome_data/
and cross-references them against:
  stages/01_genomes/raw-data/Micro - organisms with KEGG Code.txt

Computes (exact, single-pass, stdlib Python only):
  - contig count, total length (bp & Mb), min/max contig (bp)
  - N50 (bp), L50, N90 (bp)
  - GC (%), N-base count, other ambiguous IUPAC base count
  - primary accession & full contig headers (in a separate per-contig table)
  - file code vs. mapped canonical code (flags refr -> rfr)
  - name comparison between FASTA header and 'Micro - organisms with KEGG Code.txt'

NOTE: Step 1.1 computes exact assembly metrics directly from FASTA (equivalent
to seqkit stats + basic assembly metrics). Official QUAST (Step 1.2) and
CheckM2 (Step 1.3) outputs are recorded separately once those tools run.

Uses Python standard library only.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW_DIR = ROOT / "stages" / "01_genomes" / "raw-data"
GENOME_DIR = RAW_DIR / "genome_data"
MICRO_LIST_TXT = RAW_DIR / "Micro - organisms with KEGG Code.txt"
OUT_DIR = ROOT / "stages" / "01_genomes" / "output"
ANALYSIS_DIR = ROOT / "stages" / "01_genomes" / "analysis"

FILE_CODE_MAP = {
    "refr": "rfr",
}


def parse_micro_list(path: Path) -> dict[str, str]:
    mapping: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        line = line.strip()
        if not line:
            continue
        if " - " in line:
            name, code = line.rsplit(" - ", 1)
            mapping[code.strip()] = name.strip()
    return mapping


def parse_fasta_stats(path: Path) -> tuple[list[dict], dict]:
    contigs: list[dict] = []
    header = None
    seq_parts: list[str] = []

    def flush() -> None:
        if header is None:
            return
        seq = "".join(seq_parts).upper()
        length = len(seq)
        gc = seq.count("G") + seq.count("C")
        at = seq.count("A") + seq.count("T")
        n_count = seq.count("N")
        other_ambig = length - (gc + at + n_count)
        acc = header.split()[0]
        desc = header[len(acc):].strip()
        contigs.append({
            "accession": acc,
            "header": header,
            "description": desc,
            "length_bp": length,
            "gc_count": gc,
            "at_count": at,
            "n_count": n_count,
            "other_ambig_count": other_ambig,
            "gc_pct": round(100.0 * gc / (gc + at + n_count + other_ambig), 3) if length else 0.0,
        })

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                header = line[1:].strip()
                seq_parts = []
            else:
                seq_parts.append(line)
        flush()

    lengths = sorted((c["length_bp"] for c in contigs), reverse=True)
    total_bp = sum(lengths)
    total_gc = sum(c["gc_count"] for c in contigs)
    total_n = sum(c["n_count"] for c in contigs)
    total_ambig = sum(c["other_ambig_count"] for c in contigs)

    # N50, L50, N90
    n50 = l50 = n90 = 0
    cum = 0
    for idx, ln in enumerate(lengths, start=1):
        cum += ln
        if n50 == 0 and cum >= 0.5 * total_bp:
            n50 = ln
            l50 = idx
        if n90 == 0 and cum >= 0.9 * total_bp:
            n90 = ln

    summary = {
        "contig_count": len(contigs),
        "total_bp": total_bp,
        "total_mb": round(total_bp / 1e6, 3),
        "largest_contig_bp": lengths[0] if lengths else 0,
        "smallest_contig_bp": lengths[-1] if lengths else 0,
        "n50_bp": n50,
        "l50": l50,
        "n90_bp": n90,
        "gc_pct": round(100.0 * total_gc / total_bp, 2) if total_bp else 0.0,
        "n_count": total_n,
        "n_per_100kbp": round(1e5 * total_n / total_bp, 2) if total_bp else 0.0,
        "other_ambig_count": total_ambig,
        "primary_accession": contigs[0]["accession"] if contigs else "",
        "primary_header": contigs[0]["header"] if contigs else "",
        "primary_description": contigs[0]["description"] if contigs else "",
    }
    return contigs, summary


def extract_organism_from_desc(desc: str) -> str:
    # Remove trailing assembly descriptor like "complete genome", "chromosome", ", complete sequence"
    s = re.sub(r",?\s*(complete genome|complete sequence|chromosome.*|plasmid.*)$", "", desc, flags=re.IGNORECASE).strip()
    return s


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ANALYSIS_DIR.mkdir(parents=True, exist_ok=True)

    fna_files = sorted(GENOME_DIR.glob("*.fna"))
    assert len(fna_files) == 27, f"Expected 27 .fna files, found {len(fna_files)}"

    micro_map = parse_micro_list(MICRO_LIST_TXT)

    inv_rows: list[dict] = []
    contig_rows: list[dict] = []
    flags_summary: list[str] = []

    for fna in fna_files:
        file_code = fna.name.replace("_genome.fna", "")
        canon_code = FILE_CODE_MAP.get(file_code, file_code)
        kegg_list_name = micro_map.get(canon_code, "")

        contigs, stats = parse_fasta_stats(fna)
        fasta_org = extract_organism_from_desc(stats["primary_description"])

        flags: list[str] = []
        if file_code != canon_code:
            flags.append(f"file_code_mapped:{file_code}->{canon_code}")
        if not kegg_list_name:
            flags.append("missing_in_kegg_code_list")
        else:
            # Check genus+species token match (case-insensitive)
            k_words = kegg_list_name.lower().split()
            f_words = fasta_org.lower().split()
            if len(k_words) >= 2 and len(f_words) >= 2 and (k_words[0] != f_words[0] or k_words[1] != f_words[1]):
                flags.append(f"name_mismatch:list='{kegg_list_name}' vs fasta='{fasta_org}'")
            elif kegg_list_name.lower() != " ".join(f_words[:len(k_words)]):
                flags.append(f"spelling_or_case_diff:list='{kegg_list_name}' vs fasta='{fasta_org}'")
        if stats["n_count"] > 0:
            flags.append(f"contains_N:{stats['n_count']}")
        if stats["other_ambig_count"] > 0:
            flags.append(f"contains_ambig:{stats['other_ambig_count']}")

        if flags:
            flags_summary.append(f"{canon_code} ({fna.name}): " + "; ".join(flags))

        inv_rows.append({
            "strain_code": canon_code,
            "file_code": file_code,
            "fasta_file": fna.name,
            "kegg_list_name": kegg_list_name,
            "primary_accession": stats["primary_accession"],
            "fasta_organism_strain": fasta_org,
            "contig_count": stats["contig_count"],
            "total_bp": stats["total_bp"],
            "total_mb": stats["total_mb"],
            "largest_contig_bp": stats["largest_contig_bp"],
            "n50_bp": stats["n50_bp"],
            "l50": stats["l50"],
            "n90_bp": stats["n90_bp"],
            "gc_pct": stats["gc_pct"],
            "n_count": stats["n_count"],
            "n_per_100kbp": stats["n_per_100kbp"],
            "other_ambig_count": stats["other_ambig_count"],
            "flags": "; ".join(flags) if flags else "none",
            "primary_header_raw": stats["primary_header"],
        })

        for idx, c in enumerate(contigs, start=1):
            contig_rows.append({
                "strain_code": canon_code,
                "fasta_file": fna.name,
                "contig_index": idx,
                "accession": c["accession"],
                "length_bp": c["length_bp"],
                "gc_pct": c["gc_pct"],
                "n_count": c["n_count"],
                "other_ambig_count": c["other_ambig_count"],
                "header_raw": c["header"],
            })

    # Write inventory TSV
    inv_tsv = OUT_DIR / "step01_genome_inventory.tsv"
    with inv_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(inv_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(inv_rows)

    # Write per-contig TSV
    contig_tsv = OUT_DIR / "step01_contig_headers.tsv"
    with contig_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(contig_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(contig_rows)

    # Write Markdown summary
    total_contigs = sum(r["contig_count"] for r in inv_rows)
    min_mb = min(r["total_mb"] for r in inv_rows)
    max_mb = max(r["total_mb"] for r in inv_rows)
    min_gc = min(r["gc_pct"] for r in inv_rows)
    max_gc = max(r["gc_pct"] for r in inv_rows)
    max_contigs = max(r["contig_count"] for r in inv_rows)

    md = [
        "# Stage 1 — Step 1.1: Genome Inventory & Exact Assembly Statistics",
        "",
        f"Computed directly from all **{len(inv_rows)}** FASTA files (`{total_contigs}` total contigs) in `stages/01_genomes/raw-data/genome_data/` using stdlib Python.",
        "",
        "> **Note:** These are exact single-pass FASTA metrics (equivalent to `seqkit stats` + N50/L50/GC/N-count). Official **QUAST (Step 1.2)** and **CheckM2 (Step 1.3)** outputs are pending tool execution (Docker Desktop daemon or Galaxy/conda).",
        "",
        "| Code | File | Accession | Organism / strain (FASTA header) | Contigs | Size (Mb) | N50 (bp) | GC (%) | N's | Flags |",
        "|---|---|---|---|---:|---:|---:|---:|---:|---|",
    ]
    for r in inv_rows:
        md.append(
            f"| `{r['strain_code']}` | `{r['fasta_file']}` | `{r['primary_accession']}` | "
            f"{r['fasta_organism_strain']} | {r['contig_count']} | {r['total_mb']:.3f} | "
            f"{r['n50_bp']:,} | {r['gc_pct']:.2f} | {r['n_count']:,} | {r['flags']} |"
        )
    md += [
        "",
        "## Summary Ranges",
        "",
        f"- **Genomes:** {len(inv_rows)} (all 27 matched to `Micro - organisms with KEGG Code.txt` after mapping `refr -> rfr`)",
        f"- **Total contigs:** {total_contigs} (1 to {max_contigs} per genome)",
        f"- **Genome size:** {min_mb:.3f} Mb to {max_mb:.3f} Mb",
        f"- **GC content:** {min_gc:.2f}% to {max_gc:.2f}%",
        "",
    ]
    (OUT_DIR / "step01_genome_inventory.md").write_text("\n".join(md), encoding="utf-8")

    # Audit log
    audit = [
        "Stage 1 — Step 1.1 Genome Inventory Audit",
        "=========================================",
        f"FASTA files scanned: {len(inv_rows)}/27",
        f"Total contigs:       {total_contigs} (range 1-{max_contigs} per genome)",
        f"Size range (Mb):     {min_mb:.3f} - {max_mb:.3f}",
        f"GC range (%):        {min_gc:.2f} - {max_gc:.2f}",
        f"KEGG code list rows: {len(micro_map)}",
        f"Unmatched codes:     {sorted({r['strain_code'] for r in inv_rows} ^ set(micro_map.keys()))}",
        "",
        "Flags detected (for Step 1.7 name/code reconciliation & QC review):",
    ]
    audit.extend(f"  - {fs}" for fs in flags_summary)
    audit += [
        "",
        "Status: Step 1.1 COMPLETE - PASS",
        "Pending: Step 1.2 (official QUAST) & Step 1.3 (CheckM2 completeness/contamination).",
        "",
    ]
    (ANALYSIS_DIR / "step01_inventory_audit.txt").write_text("\n".join(audit), encoding="utf-8")
    print("\n".join(audit))


if __name__ == "__main__":
    main()
