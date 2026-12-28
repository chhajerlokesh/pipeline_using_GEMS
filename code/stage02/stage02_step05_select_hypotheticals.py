#!/usr/bin/env python3
"""
Stage 2 — Step 2.5: Select Hypothetical ET Proteins & Prep ColabFold Input

Follows PDF Step 2.5 ('Only for hypotheticals that carry CxxCH motifs or sit
next to electron-transfer genes').

Scans all 27 NCBI PGAP GFF3 + .faa files to identify hypothetical proteins that:
  (A) Carry >= 2 canonical C..CH motifs (multiheme cytochrome candidates), OR
  (B) Sit within +-2 genes (same contig) of a Step 2.4 electron-transfer gene.

Exports:
  - output/step05_colabfold/step05_colabfold_candidates.tsv (tracked metadata)
  - output/step05_colabfold/colabfold_priority_cxxch.faa (gitignored; ready for colabfold_batch)
  - output/step05_colabfold/step05_colabfold_status.md (exact GPU/Colab command & caveat)
  - analysis/step05_colabfold_audit.txt

Does NOT fabricate predicted PDB structures or pLDDT scores (no local GPU / ColabFold).
Uses Python standard library only.
"""

from __future__ import annotations

import csv
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PGAP_DIR = ROOT / "stages" / "02_capability" / "output" / "step01_annotations" / "pgap"
S1_MASTER = ROOT / "stages" / "01_genomes" / "output" / "step07_master_genome_inventory.tsv"
S2_ET_HITS = ROOT / "stages" / "02_capability" / "output" / "step04_et_screens" / "electron_transfer_screen_all_hits.tsv"
OUT_DIR = ROOT / "stages" / "02_capability" / "output" / "step05_colabfold"
ANALYSIS_DIR = ROOT / "stages" / "02_capability" / "analysis"

CXXCH_RE = re.compile(r"C..CH")


def parse_gff_cds_ordered(gff_path: Path) -> dict[str, list[dict]]:
    """Return {contig: ordered list of CDS dicts}."""
    by_contig: dict[str, list[dict]] = {}
    with gff_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            attrs = {}
            for item in parts[8].split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    attrs[k] = v
            pid = attrs.get("protein_id", "")
            lt = attrs.get("locus_tag", "") or attrs.get("old_locus_tag", "")
            prod = attrs.get("product", "").replace("%2C", ",").replace("%3B", ";").replace("%2F", "/")
            if not (pid or lt):
                continue
            by_contig.setdefault(parts[0], []).append({
                "contig": parts[0],
                "start": int(parts[3]),
                "end": int(parts[4]),
                "strand": parts[6],
                "protein_id": pid,
                "locus_tag": lt or pid,
                "product": prod,
                "is_hypo": "hypothetical protein" in prod.lower(),
            })
    for contig in by_contig:
        by_contig[contig].sort(key=lambda d: d["start"])
    return by_contig


def load_faa_seqs(faa_path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    pid = None
    buf: list[str] = []
    with faa_path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            ln = raw.strip()
            if not ln:
                continue
            if ln.startswith(">"):
                if pid is not None:
                    seqs[pid] = "".join(buf).upper()
                pid = ln[1:].split()[0]
                buf = []
            else:
                buf.append(ln)
        if pid is not None:
            seqs[pid] = "".join(buf).upper()
    return seqs


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ANALYSIS_DIR.mkdir(parents=True, exist_ok=True)

    with S1_MASTER.open(encoding="utf-8") as fh:
        master_rows = list(csv.DictReader(fh, delimiter="\t"))

    et_loci_by_strain: dict[str, dict[str, set[str]]] = {}
    with S2_ET_HITS.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            sc = r["strain_code"]
            lt = r["locus_tag"]
            et_loci_by_strain.setdefault(sc, {}).setdefault(lt, set()).add(r["feature"])

    candidates: list[dict] = []
    priority_seqs: list[tuple[str, str]] = []
    reason_counts: Counter = Counter()

    for mr in master_rows:
        code = mr["strain_code"]
        domain = mr["domain"]
        gff_path = PGAP_DIR / f"{code}.gff3"
        faa_path = PGAP_DIR / f"{code}.faa"
        if not gff_path.exists() or not faa_path.exists():
            continue

        et_map = et_loci_by_strain.get(code, {})
        seqs = load_faa_seqs(faa_path)
        by_contig = parse_gff_cds_ordered(gff_path)

        for contig, cds_list in by_contig.items():
            for idx, cds in enumerate(cds_list):
                if not cds["is_hypo"]:
                    continue
                seq = seqs.get(cds["protein_id"], "")
                if not seq:
                    continue
                n_cxxch = len(CXXCH_RE.findall(seq))
                has_cxxch = n_cxxch >= 2

                # Check +-2 flanking genes on same contig for Step 2.4 ET gene
                neighbor_hits: list[str] = []
                for j in range(max(0, idx - 2), min(len(cds_list), idx + 3)):
                    if j == idx:
                        continue
                    nlt = cds_list[j]["locus_tag"]
                    if nlt in et_map:
                        feats = ",".join(sorted(et_map[nlt]))
                        neighbor_hits.append(f"{nlt}({feats})")

                has_neighbor = len(neighbor_hits) > 0
                if not (has_cxxch or has_neighbor):
                    continue

                if has_cxxch and has_neighbor:
                    tier = "TIER1_CXXCH_AND_ET_NEIGHBOR"
                elif has_cxxch:
                    tier = "TIER1_CXXCH_GE2"
                else:
                    tier = "TIER2_ET_NEIGHBOR_ONLY"
                reason_counts[tier] += 1

                # Export Tier 1 (all CxxCH >= 2 hypotheticals) into ready-to-fold FASTA
                if has_cxxch:
                    priority_seqs.append((f"{code}|{cds['locus_tag']}|{cds['protein_id']}|cxxch={n_cxxch}", seq))

                candidates.append({
                    "strain_code": code,
                    "domain": domain,
                    "locus_tag": cds["locus_tag"],
                    "protein_id": cds["protein_id"],
                    "contig": contig,
                    "length_aa": len(seq),
                    "cxxch_count": n_cxxch,
                    "neighbor_et_genes": "; ".join(neighbor_hits) if neighbor_hits else "none",
                    "priority_tier": tier,
                    "colabfold_status": "PENDING_GPU_COLABFOLD",
                })

    # Write tracked metadata TSV
    tsv_path = OUT_DIR / "step05_colabfold_candidates.tsv"
    with tsv_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(candidates[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(candidates)

    # Write priority FASTA (gitignored via *.faa) ready for Google Colab / ColabFold
    faa_out = OUT_DIR / "colabfold_priority_cxxch.faa"
    with faa_out.open("w", encoding="utf-8") as fh:
        for hdr, seq in priority_seqs:
            fh.write(f">{hdr}\n")
            for k in range(0, len(seq), 80):
                fh.write(seq[k:k + 80] + "\n")

    # Write status & exact ColabFold run instructions
    md = [
        "# Stage 2 — Step 2.5: Hypothetical ET Candidates for ColabFold",
        "",
        "**Status:** `PENDING_GPU_COLABFOLD` *(no local GPU or ColabFold DB on this Mac; no PDB structures or pLDDT scores fabricated)*.",
        "",
        "## Selection Counts (exact GFF3 +-2 gene neighborhood + `CxxCH >= 2`)",
        "",
        f"- **Tier 1 (`CxxCH >= 2` + adjacent ET gene):** `{reason_counts['TIER1_CXXCH_AND_ET_NEIGHBOR']}`",
        f"- **Tier 1 (`CxxCH >= 2` only):** `{reason_counts['TIER1_CXXCH_GE2']}`",
        f"- **Tier 2 (adjacent to ET gene only, `+-2` CDS):** `{reason_counts['TIER2_ET_NEIGHBOR_ONLY']}`",
        f"- **Total candidates logged:** **`{len(candidates)}`** (`step05_colabfold_candidates.tsv`)",
        f"- **Priority FASTA exported:** `{len(priority_seqs)}` sequences → `output/step05_colabfold/colabfold_priority_cxxch.faa` (gitignored)",
        "",
        "## Ready-to-Run ColabFold Command (Google Colab GPU)",
        "",
        "```bash",
        "colabfold_batch colabfold_priority_cxxch.faa colabfold_out/ --num-recycle 3 --amber",
        "```",
        "",
        "> **Caveat (PDF p. 19):** Do **not** interpret local geometry where `pLDDT < 70`. Structure prediction is optional here — **Stage 10** runs the same tool specifically for top shortlisted DIET consortia after Stage 9.",
        "",
    ]
    (OUT_DIR / "step05_colabfold_status.md").write_text("\n".join(md), encoding="utf-8")

    audit = [
        "Stage 2 — Step 2.5 ColabFold Candidate Selection Audit",
        "======================================================",
        f"Total hypothetical ET candidates selected: {len(candidates)}",
        f"  - TIER1_CXXCH_AND_ET_NEIGHBOR:           {reason_counts['TIER1_CXXCH_AND_ET_NEIGHBOR']}",
        f"  - TIER1_CXXCH_GE2:                       {reason_counts['TIER1_CXXCH_GE2']}",
        f"  - TIER2_ET_NEIGHBOR_ONLY:                {reason_counts['TIER2_ET_NEIGHBOR_ONLY']}",
        f"Priority Tier-1 FASTA exported:            {len(priority_seqs)} seqs (colabfold_priority_cxxch.faa, gitignored)",
        "",
        "GPU execution status: PENDING_GPU_COLABFOLD (no local GPU; zero structures/pLDDT fabricated).",
        "Note: Same tool as optional Stage 10; can be deferred until top DIET consortia are shortlisted in Stage 9.",
        "",
        "OVERALL STATUS: PREPARED_PENDING_OPTIONAL_GPU",
        "",
    ]
    (ANALYSIS_DIR / "step05_colabfold_audit.txt").write_text("\n".join(audit), encoding="utf-8")
    print("\n".join(audit))


if __name__ == "__main__":
    main()
