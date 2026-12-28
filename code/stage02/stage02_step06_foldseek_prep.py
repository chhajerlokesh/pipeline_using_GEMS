#!/usr/bin/env python3
"""
Stage 2 — Step 2.6: Foldseek Structural Homology Search Queue

Prepares the tabular Foldseek (`easy-search` -> `.m8` format against PDB /
AlphaFold DB) queue from Step 2.5's Tier-1 hypothetical ET candidates
(CxxCH >= 2, prioritizing the 13 proteins adjacent to ET operons).

HONEST STATUS: No ColabFold PDB files exist yet (Step 2.5 requires a GPU /
Google Colab), so Foldseek cannot yet be executed and NO `.m8` structural hits
or recovered functions are fabricated. All entries are marked
`PENDING_STEP25_PDB`.

Uses Python standard library only.
"""

from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
IN_TSV = ROOT / "stages" / "02_capability" / "output" / "step05_colabfold" / "step05_colabfold_candidates.tsv"
OUT_DIR = ROOT / "stages" / "02_capability" / "output" / "step06_foldseek"
ANALYSIS_DIR = ROOT / "stages" / "02_capability" / "analysis"


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ANALYSIS_DIR.mkdir(parents=True, exist_ok=True)

    with IN_TSV.open(encoding="utf-8") as fh:
        all_cands = list(csv.DictReader(fh, delimiter="\t"))

    tier1 = [r for r in all_cands if r["priority_tier"].startswith("TIER1_")]
    # Highest priority first: both CxxCH>=2 AND ET neighbor, then highest CxxCH count
    tier1.sort(key=lambda r: (0 if r["priority_tier"] == "TIER1_CXXCH_AND_ET_NEIGHBOR" else 1, -int(r["cxxch_count"]), r["strain_code"]))

    queue_rows = []
    for rank, r in enumerate(tier1, start=1):
        queue_rows.append({
            "priority_rank": rank,
            "strain_code": r["strain_code"],
            "domain": r["domain"],
            "locus_tag": r["locus_tag"],
            "protein_id": r["protein_id"],
            "length_aa": r["length_aa"],
            "cxxch_count": r["cxxch_count"],
            "priority_tier": r["priority_tier"],
            "neighbor_et_genes": r["neighbor_et_genes"],
            "expected_pdb": f"colabfold_out/{r['strain_code']}_{r['locus_tag']}_rank_001.pdb",
            "foldseek_db_target": "PDB / AlphaFold DB (search.foldseek.com or local pdb100)",
            "foldseek_status": "PENDING_STEP25_PDB",
            "recovered_function": "PENDING",
        })

    q_tsv = OUT_DIR / "step06_foldseek_queue.tsv"
    with q_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(queue_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(queue_rows)

    n_both = sum(1 for r in queue_rows if r["priority_tier"] == "TIER1_CXXCH_AND_ET_NEIGHBOR")
    md = [
        "# Stage 2 — Step 2.6: Foldseek Structural Search Queue",
        "",
        "**Status:** `PENDING_STEP25_PDB` *(depends on Step 2.5 ColabFold PDB outputs; zero `.m8` hits fabricated)*.",
        "",
        f"- **Queued Tier-1 proteins:** **`{len(queue_rows)}`** (`{n_both}` carry `CxxCH >= 2` **and** sit next to ET operons; `{len(queue_rows) - n_both}` carry `CxxCH >= 2` elsewhere)",
        "- **Top web option (zero local DB):** upload ranked PDBs (`pLDDT >= 70` regions only) to [search.foldseek.com](https://search.foldseek.com/search).",
        "- **Local CLI command (once PDBs & DB are available):**",
        "",
        "```bash",
        "foldseek easy-search colabfold_out/ pdb100 step06_foldseek_hits.m8 tmp/ \\",
        "  --format-output query,target,fident,alnlen,evalue,bits,alntmscore,lddt",
        "```",
        "",
        "> **Caveat:** Do **not** submit or interpret low-confidence regions (`pLDDT < 70`). Structure homology confirms fold family only — not conductivity.",
        "",
    ]
    (OUT_DIR / "step06_foldseek_status.md").write_text("\n".join(md), encoding="utf-8")

    audit = [
        "Stage 2 — Step 2.6 Foldseek Queue Audit",
        "=======================================",
        f"Tier-1 candidates queued for Foldseek: {len(queue_rows)}",
        f"  - Highest priority (CxxCH>=2 + ET neighbor): {n_both}",
        f"  - Secondary priority (CxxCH>=2 only):        {len(queue_rows) - n_both}",
        "",
        "Execution status: PENDING_STEP25_PDB (awaiting Step 2.5 ColabFold GPU PDB outputs).",
        "No .m8 structural hits or recovered annotations were fabricated.",
        "",
        "OVERALL STATUS: PREPARED_PENDING_STEP25_PDB",
        "",
    ]
    (ANALYSIS_DIR / "step06_foldseek_audit.txt").write_text("\n".join(audit), encoding="utf-8")
    print("\n".join(audit))


if __name__ == "__main__":
    main()
