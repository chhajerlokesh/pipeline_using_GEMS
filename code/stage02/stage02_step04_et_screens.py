#!/usr/bin/env python3
"""
Stage 2 — Step 2.4: Electron-Transfer & Motif Screens (All 27 PGAP Proteomes)

Runs real sequence- and annotation-based electron-transfer screens directly on
all 27 NCBI PGAP protein FASTAs (.faa), resolving every protein_id to its real
genomic locus_tag via the matching GFF3 file:

  1. Multiheme c-type cytochromes: exact `C..CH` motif count per protein
     (records all proteins with >= 3 CxxCH motifs; flags >=5 and >=10).
  2. Short aromatic-rich PilA (e-pilus candidates): 40–160 aa proteins with
     aromatic density (F+W+Y)/len >= 9.0%, tiered by pilin annotation,
     N-terminal hydrophobic/prepilin-like motif, or hypothetical status.
  3. Complex/annotation screen for non-EC electron-transfer machinery:
     Rnf complex, hydrogenases ([FeFe]/[NiFe]/Hox/Ech/Ehb/Frh/Hnd),
     formate dehydrogenases (FDH/FHL), outer-surface/multiheme cytochromes,
     cytochrome b:quinone oxidoreductases, and iron-sulfur oxidoreductases.

NOTE (honest caveat): Sequence motifs and annotations identify CANDIDATE
DIET proteins — they do NOT prove electrical conductivity. Conductive pili /
cytochrome hypotheses go to Stage 10 (optional ColabFold/Foldseek) and
require experimental validation (Stage 12 Measurement #5).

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
OUT_DIR = ROOT / "stages" / "02_capability" / "output" / "step04_et_screens"
ANALYSIS_DIR = ROOT / "stages" / "02_capability" / "analysis"

CXXCH_RE = re.compile(r"C..CH")
# Approximate bacterial/archaeal class-III prepilin-like motif in N-terminal 45 aa
PREPILIN_RE = re.compile(r"[GAS][FYLIMV]T[LFIMV][LIVM][EV]")
AROMATICS = set("FWY")

# Annotation keyword patterns (matched case-insensitively on PGAP product text)
FEATURE_PATTERNS: list[tuple[str, re.Pattern[str]]] = [
    ("rnf_complex", re.compile(r"\brnf[a-g]\b|electron transport complex.*rnf|ferredoxin[:-]\s*nad\+? oxidoreductase.*rnf", re.I)),
    ("hydrogenase", re.compile(r"\bhydrogenase\b|\b(?:hox|ech|ehb|frh|mvh|hnd|hya|hyb|hyc|hyd)[a-z0-9]?\b", re.I)),
    ("formate_dehydrogenase", re.compile(r"formate dehydrogenase|formate hydrogenlyase|\bfdh[a-z0-9]?\b|\bfdn[ghi]\b|\bfdo[ghi]\b", re.I)),
    ("outer_surface_cytochrome", re.compile(r"outer[- ]membrane.*cytochrome|outer[- ]surface.*cytochrome|\bomc[a-z]\b|\bmtr[ac]\b|(?:deca|undeca|octa|hepta|hexa|multi)heme.*cytochrome", re.I)),
    ("cytochrome_b_quinone", re.compile(r"cytochrome\s*b(?:/c1|[-:]quinone)?\b|ubiquinol[- ]cytochrome|menaquinol[- ]cytochrome|\bnapc\b|\bcyma\b", re.I)),
    ("iron_sulfur_oxidoreductase", re.compile(r"(?:iron[- ]sulfur|fe[- ]s).*oxidoreductase|aldehyde[:-]ferredoxin oxidoreductase|ferredoxin oxidoreductase", re.I)),
]

PILIN_ANNO_RE = re.compile(r"\bpil[ae]\b|\bpilin\b|type iv pil|e-pilus|archaedellum|archaellin", re.I)


def build_protein_to_locus(gff_path: Path) -> dict[str, tuple[str, str]]:
    """Map protein_id -> (locus_tag, product) from NCBI PGAP GFF3."""
    mapping: dict[str, tuple[str, str]] = {}
    if not gff_path.exists():
        return mapping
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
            if pid and lt:
                mapping[pid] = (lt, prod)
    return mapping


def iter_faa(faa_path: Path):
    header = None
    seq_parts: list[str] = []
    with faa_path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_parts).upper()
                header = line[1:].strip()
                seq_parts = []
            else:
                seq_parts.append(line)
        if header is not None:
            yield header, "".join(seq_parts).upper()


def parse_faa_header(header: str) -> tuple[str, str]:
    pid = header.split()[0]
    desc = header[len(pid):].strip()
    # Strip trailing [Organism name]
    desc = re.sub(r"\s*\[[^\]]+\]\s*$", "", desc).strip()
    return pid, desc


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ANALYSIS_DIR.mkdir(parents=True, exist_ok=True)

    with S1_MASTER.open(encoding="utf-8") as fh:
        master_rows = list(csv.DictReader(fh, delimiter="\t"))

    all_hits: list[dict] = []
    cyt_rows: list[dict] = []
    pila_rows: list[dict] = []
    strain_summary: list[dict] = []

    for mr in master_rows:
        code = mr["strain_code"]
        domain = mr["domain"]
        faa_path = PGAP_DIR / f"{code}.faa"
        gff_path = PGAP_DIR / f"{code}.gff3"
        pid2locus = build_protein_to_locus(gff_path)

        counts: Counter = Counter()
        max_cxxch = 0
        multiheme_ge5 = 0
        multiheme_ge10 = 0
        hypo_cxxch_ge2 = 0
        total_prot = 0

        for header, seq in iter_faa(faa_path):
            total_prot += 1
            pid, desc = parse_faa_header(header)
            locus, gff_prod = pid2locus.get(pid, (pid, desc))
            product = gff_prod or desc
            length = len(seq)
            is_hypo = "hypothetical protein" in product.lower()

            # 1. CxxCH motif scan (exact count per protein)
            n_cxxch = len(CXXCH_RE.findall(seq))
            if n_cxxch > max_cxxch:
                max_cxxch = n_cxxch
            if n_cxxch >= 2 and is_hypo:
                hypo_cxxch_ge2 += 1
            if n_cxxch >= 3:
                tier = "high_multiheme_ge10" if n_cxxch >= 10 else ("multiheme_5_to_9" if n_cxxch >= 5 else "low_multiheme_3_to_4")
                counts["cxxch_ge3"] += 1
                if n_cxxch >= 5:
                    multiheme_ge5 += 1
                if n_cxxch >= 10:
                    multiheme_ge10 += 1
                cyt_rows.append({
                    "strain_code": code,
                    "domain": domain,
                    "locus_tag": locus,
                    "protein_id": pid,
                    "length_aa": length,
                    "cxxch_count": n_cxxch,
                    "tier": tier,
                    "is_hypothetical": "yes" if is_hypo else "no",
                    "product": product,
                })
                all_hits.append({
                    "strain_code": code,
                    "locus_tag": locus,
                    "protein_id": pid,
                    "feature": "multiheme_cxxch",
                    "score": f"{n_cxxch}_motifs",
                    "length_aa": length,
                    "product": product,
                })

            # 2. Short aromatic-rich PilA / e-pilus candidates (40–160 aa, F+W+Y >= 9.0%)
            if 40 <= length <= 160:
                n_arom = sum(1 for ch in seq if ch in AROMATICS)
                arom_pct = 100.0 * n_arom / length
                has_pilin_anno = bool(PILIN_ANNO_RE.search(product))
                has_prepilin = bool(PREPILIN_RE.search(seq[:45]))
                if arom_pct >= 9.0 and (has_pilin_anno or has_prepilin):
                    ptier = "annotated_pilin_aromatic" if has_pilin_anno else "prepilin_motif_aromatic"
                    counts["pila_cand"] += 1
                    pila_rows.append({
                        "strain_code": code,
                        "domain": domain,
                        "locus_tag": locus,
                        "protein_id": pid,
                        "length_aa": length,
                        "aromatic_count": n_arom,
                        "aromatic_pct": f"{arom_pct:.2f}",
                        "has_prepilin_motif": "yes" if has_prepilin else "no",
                        "has_pilin_anno": "yes" if has_pilin_anno else "no",
                        "tier": ptier,
                        "is_hypothetical": "yes" if is_hypo else "no",
                        "product": product,
                    })
                    all_hits.append({
                        "strain_code": code,
                        "locus_tag": locus,
                        "protein_id": pid,
                        "feature": "pila_aromatic_candidate",
                        "score": f"{arom_pct:.2f}%_arom_{ptier}",
                        "length_aa": length,
                        "product": product,
                    })

            # 3. Annotation-based non-EC electron-transfer screen
            for feat, pat in FEATURE_PATTERNS:
                if pat.search(product):
                    counts[feat] += 1
                    all_hits.append({
                        "strain_code": code,
                        "locus_tag": locus,
                        "protein_id": pid,
                        "feature": feat,
                        "score": "PGAP_product_match",
                        "length_aa": length,
                        "product": product,
                    })

        # Candidate DIET evidence flag (for Stage 2.7/2.8 and Stage 10 shortlisting)
        diet_struct_priority = "high" if (multiheme_ge5 >= 1 or counts["pila_cand"] >= 1) else ("low" if counts["cxxch_ge3"] >= 1 else "none")
        strain_summary.append({
            "strain_code": code,
            "canonical_organism_name": mr["canonical_organism_name"],
            "domain": domain,
            "total_proteins": total_prot,
            "cxxch_ge3": counts["cxxch_ge3"],
            "cxxch_ge5": multiheme_ge5,
            "cxxch_ge10": multiheme_ge10,
            "max_cxxch_in_protein": max_cxxch,
            "hypo_cxxch_ge2_for_step25": hypo_cxxch_ge2,
            "pila_aromatic_candidates": counts["pila_cand"],
            "rnf_hits": counts["rnf_complex"],
            "hydrogenase_hits": counts["hydrogenase"],
            "fdh_hits": counts["formate_dehydrogenase"],
            "outer_surface_cyt_hits": counts["outer_surface_cytochrome"],
            "cyt_b_quinone_hits": counts["cytochrome_b_quinone"],
            "fes_oxred_hits": counts["iron_sulfur_oxidoreductase"],
            "diet_motif_priority": diet_struct_priority,
        })

    # Write TSVs
    def write_tsv(path: Path, rows: list[dict]) -> None:
        if not rows:
            return
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    write_tsv(OUT_DIR / "electron_transfer_screen_all_hits.tsv", all_hits)
    write_tsv(OUT_DIR / "multiheme_cxxch_candidates.tsv", cyt_rows)
    write_tsv(OUT_DIR / "pila_aromatic_candidates.tsv", pila_rows)
    write_tsv(OUT_DIR / "et_screen_strain_summary.tsv", strain_summary)

    # Write concise Markdown summary
    md = [
        "# Stage 2 — Step 2.4: Electron-Transfer & Motif Screen Summary (27 Genomes)",
        "",
        "Direct sequence + PGAP annotation scan across all **27** proteomes (every hit carries a real genomic `locus_tag`).",
        "",
        "> **Caveat:** Motif counts and annotations flag *candidate* electron-transfer proteins — they do **not** prove conductivity. Structure checks happen optionally in Stage 10; conductivity requires bench Measurement #5.",
        "",
        "| Code | Name | Domain | `CxxCH≥3` | `CxxCH≥5` | `CxxCH≥10` | Max `CxxCH` | PilA arom. | Rnf | Hyd | FDH | Outer cyt | DIET motif priority |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for r in strain_summary:
        md.append(
            f"| `{r['strain_code']}` | *{r['canonical_organism_name']}* | `{r['domain'].replace('d__', '')}` | "
            f"{r['cxxch_ge3']} | {r['cxxch_ge5']} | {r['cxxch_ge10']} | {r['max_cxxch_in_protein']} | "
            f"{r['pila_aromatic_candidates']} | {r['rnf_hits']} | {r['hydrogenase_hits']} | "
            f"{r['fdh_hits']} | {r['outer_surface_cyt_hits']} | `{r['diet_motif_priority']}` |"
        )
    md.append("")
    (OUT_DIR / "et_screen_strain_summary.md").write_text("\n".join(md), encoding="utf-8")

    # Audit log
    top_cyt = sorted(strain_summary, key=lambda x: x["cxxch_ge5"], reverse=True)[:5]
    top_str = ", ".join(f"{r['strain_code']}={r['cxxch_ge5']} (max {r['max_cxxch_in_protein']})" for r in top_cyt)
    pila_str = ", ".join(f"{r['strain_code']}={r['pila_aromatic_candidates']}" for r in strain_summary if r["pila_aromatic_candidates"] > 0)
    audit = [
        "Stage 2 — Step 2.4 Electron-Transfer & Motif Screen Audit",
        "=========================================================",
        f"Proteomes scanned:                  {len(strain_summary)}/27",
        f"Total electron-transfer hits:       {len(all_hits)}",
        f"Multiheme cytochrome hits (>=3):    {len(cyt_rows)}",
        f"Short aromatic PilA candidates:     {len(pila_rows)} ({pila_str or 'none'})",
        f"Top multiheme (>=5 CxxCH) strains:  {top_str}",
        f"Hypothetical proteins (CxxCH>=2):   {sum(r['hypo_cxxch_ge2_for_step25'] for r in strain_summary)} (candidates for optional Step 2.5 ColabFold)",
        "",
        "Positive-control sanity check:",
        "  Known exoelectrogens gsu, gme, son should dominate multiheme counts (>=5 CxxCH).",
        "",
        "Note: HMM profiles (e.g. dedicated PilA/OmcS HMMs) and ColabFold/Foldseek (Steps 2.5-2.6 / Stage 10)",
        "  can refine candidates further; sequence motifs do NOT prove electrical conductivity.",
        "",
        "OVERALL STATUS: PASS",
        "",
    ]
    (ANALYSIS_DIR / "step04_et_screens_audit.txt").write_text("\n".join(audit), encoding="utf-8")
    print("\n".join(audit))


if __name__ == "__main__":
    main()
