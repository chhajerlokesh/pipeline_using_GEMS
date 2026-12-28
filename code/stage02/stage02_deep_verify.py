#!/usr/bin/env python3
"""
Stage 2 Deep PDF-Fidelity Verification (Steps 2.1, 2.2, 2.3, 2.4).

Performs real, cached, non-fabricated checks required by DIET-SynCom v3 PDF pp. 7-8:
  - Step 2.3: Fetch & confirm missing PDF starting-table KOs (K01715, K00074,
              K00029, K14110, K18005, K07782) from KEGG REST API.
  - Step 2.4: Fetch curated UniProt reference proteins (DIET outer-surface
              cytochromes/PilA/MtrCAB/CymA/MmcA, Rnf, M1 propionate enzymes
              incl. EC 2.1.3.1 & 1.1.1.37/38/40, and M4/M5 archaeal markers),
              build a DIAMOND DB, and run `diamond blastp --sensitive` against
              ALL 27 actual local PGAP .faa proteomes.
  - Step 2.1: Run the SAME `diamond blastp` against the 12 archaeal Prodigal
              .faa files and directly compare PGAP vs. Prodigal M4/M5 marker
              recovery (PDF p. 7: "keep the annotation with fewer missing markers").
  - Step 2.2: Verify the 6 SAME_SPECIES_DIFF_STRAIN genomes directly on their
              ACTUAL local PGAP .faa via DIAMOND hits to the marker panel.
"""

from __future__ import annotations

import csv
import json
import re
import subprocess
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
STAGE2 = ROOT / "stages" / "02_capability"
OUT = STAGE2 / "output"
ANA = STAGE2 / "analysis"
KO_CACHE = STAGE2 / "raw-data" / "kegg_ko_cache"
REF_CACHE = STAGE2 / "raw-data" / "uniprot_ref_cache"
PGAP_DIR = OUT / "step01_annotations" / "pgap"
PRODIGAL_DIR = OUT / "step01_annotations" / "prodigal_faa"

MASTER_TSV = ROOT / "stages" / "01_genomes" / "output" / "step07_master_genome_inventory.tsv"
KO_SUM_TSV = OUT / "step02_ko_summary.tsv"
STEP03_TSV = OUT / "step03_confirmed_marker_kos.tsv"

# Curated UniProt queries: (panel_group, short_label, uniprot_query, max_seqs)
UNIPROT_QUERIES: list[tuple[str, str, str, int]] = [
    # --- DIET / conductive pili & multiheme cytochromes ---
    ("DIET_CYT", "OmcS_gsu", "gene:omcS AND organism_id:243231", 1),
    ("DIET_CYT", "OmcZ_gsu", "gene:omcZ AND organism_id:243231", 1),
    ("DIET_CYT", "OmcE_gsu", "gene:omcE AND organism_id:243231", 1),
    ("DIET_CYT", "OmcB_gsu", "gene:omcB AND organism_id:243231", 1),
    ("DIET_CYT", "PpcA_gsu", "gene:ppcA AND organism_id:243231", 1),
    ("DIET_CYT", "MacA_gsu", "gene:macA AND organism_id:243231", 1),
    ("DIET_PILA", "PilA_gsu", "gene:pilA AND organism_id:243231", 2),
    ("DIET_PILA", "PilA_gme", "gene:pilA AND organism_id:269799", 2),
    ("DIET_CYT", "MtrC_son", "gene:mtrC AND organism_id:211586", 1),
    ("DIET_CYT", "MtrA_son", "gene:mtrA AND organism_id:211586", 1),
    ("DIET_CYT", "MtrB_son", "gene:mtrB AND organism_id:211586", 1),
    ("DIET_CYT", "OmcA_son", "gene:omcA AND organism_id:211586", 1),
    ("DIET_CYT", "CymA_son", "gene:cymA AND organism_id:211586", 1),
    ("DIET_CYT", "MmcA_mac", "gene:MA_0658 AND organism_id:188937", 1),
    ("DIET_RNF", "Rnf_mac", "(gene:rnfA OR gene:rnfB OR gene:rnfC OR gene:rnfD OR gene:rnfE OR gene:rnfG) AND organism_id:188937", 6),
    ("DIET_RNF", "Rnf_ckl", "(gene:rnfA OR gene:rnfB OR gene:rnfC OR gene:rnfD OR gene:rnfE OR gene:rnfG) AND organism_id:431943", 6),
    ("DIET_CYT", "MtrA_mba", "gene:mtrA AND organism_id:188937", 1),
    # --- M1 propionate pathway references (incl. 2.1.3.1, 6.4.1.3, 5.4.99.2, 7.2.4.2, 1.1.1.37/38/40) ---
    ("M1_PROP", "MmcT_2.1.3.1_pfr", "ec:2.1.3.1 AND reviewed:true", 3),
    ("M1_PROP", "PccAB_6.4.1.3", "ec:6.4.1.3 AND reviewed:true AND taxonomy_id:2", 4),
    ("M1_PROP", "MutAB_5.4.99.2", "ec:5.4.99.2 AND reviewed:true AND taxonomy_id:2", 3),
    ("M1_PROP", "OadA_7.2.4.2", "ec:7.2.4.2 AND reviewed:true AND taxonomy_id:2", 3),
    ("M1_PROP", "Mdh_1.1.1.37", "ec:1.1.1.37 AND reviewed:true AND taxonomy_id:2", 2),
    ("M1_PROP", "MaeA_1.1.1.38", "ec:1.1.1.38 AND reviewed:true AND taxonomy_id:2", 2),
    ("M1_PROP", "MaeB_1.1.1.40", "ec:1.1.1.40 AND reviewed:true AND taxonomy_id:2", 2),
    ("M1_PROP", "SucCD_6.2.1.5", "ec:6.2.1.5 AND reviewed:true AND taxonomy_id:2", 2),
    ("M1_PROP", "SdhAB_1.3.5.1", "ec:1.3.5.1 AND (gene:sdhA OR gene:sdhB) AND reviewed:true AND organism_id:83333", 2),
    # --- M2 extra PDF KOs (crotonase K01715 / 4.2.1.17 & hbd K00074 / 1.1.1.157) ---
    ("M2_BUTY", "Crt_K01715_4.2.1.17", "gene:crt AND ec:4.2.1.17 AND reviewed:true", 2),
    ("M2_BUTY", "Hbd_K00074_1.1.1.157", "gene:hbd AND ec:1.1.1.157 AND reviewed:true", 2),
    ("M2_BUTY", "Bcd_1.3.8.1", "gene:bcd AND ec:1.3.8.1 AND organism_id:431943", 1),
    ("M2_BUTY", "EtfAB_ckl", "(gene:etfA OR gene:etfB) AND organism_id:431943", 2),
    ("M2_BUTY", "Thl_2.3.1.9", "ec:2.3.1.9 AND gene:thlA AND reviewed:true", 2),
    # --- M3 ethanol/acetate ---
    ("M3_ETOH", "Adh_1.1.1.1", "ec:1.1.1.1 AND reviewed:true AND organism_id:83333", 2),
    ("M3_ETOH", "Ald_1.2.1.10", "ec:1.2.1.10 AND reviewed:true AND taxonomy_id:2", 2),
    ("M3_ETOH", "AckA_2.7.2.1", "gene:ackA AND organism_id:188937", 1),
    ("M3_ETOH", "Pta_2.3.1.8", "gene:pta AND organism_id:188937", 1),
    ("M3_ETOH", "Acs_6.2.1.1", "gene:acs AND ec:6.2.1.1 AND organism_id:188937", 1),
    # --- M4 / M5 archaeal methanogenesis core (for Step 2.1 PGAP vs Prodigal & Step 2.2 diff-strains!) ---
    ("M4_METH", "McrABG_mth", "(gene:mcrA OR gene:mcrB OR gene:mcrG) AND organism_id:187420", 3),
    ("M4_METH", "McrABG_mac", "(gene:mcrA OR gene:mcrB OR gene:mcrG) AND organism_id:188937", 3),
    ("M4_METH", "FwdA_mth", "gene:fwdA AND organism_id:187420", 1),
    ("M4_METH", "Ftr_mth", "gene:ftr AND organism_id:187420", 1),
    ("M4_METH", "Mch_mth", "gene:mch AND organism_id:187420", 1),
    ("M4_METH", "Mtd_mth", "gene:mtd AND organism_id:187420", 1),
    ("M4_METH", "Mer_mth", "gene:mer AND organism_id:187420", 1),
    ("M4_METH", "MtrAEH_mth", "(gene:mtrA OR gene:mtrE OR gene:mtrH) AND organism_id:187420", 3),
    ("M4_METH", "HdrABC_mth", "(gene:hdrA OR gene:hdrB OR gene:hdrC) AND organism_id:187420", 3),
    ("M4_METH", "HdrDE_mac", "(gene:hdrD OR gene:hdrE) AND organism_id:188937", 2),
    ("M4_METH", "FrhAGB_mth", "(gene:frhA OR gene:frhG OR gene:frhB) AND organism_id:187420", 3),
    ("M5_ACET", "CdhABCDE_mac", "(gene:cdhA OR gene:cdhB OR gene:cdhC OR gene:cdhD OR gene:cdhE) AND organism_id:188937", 5),
    # --- M6a FDH / hydrogenase & M7 QS ---
    ("M6a_MIET", "FdhA_sfu", "ec:1.17.1.9 AND organism_id:335543", 2),
    ("M6a_MIET", "HyaAB_ecoli", "(gene:hyaA OR gene:hyaB) AND organism_id:83333", 2),
    ("M7_QS", "LasI_pae", "gene:lasI AND organism_id:208964", 1),
    ("M7_QS", "LasR_pae", "gene:lasR AND organism_id:208964", 1),
    ("M7_QS", "AiiA_lactonase", "gene:aiiA AND reviewed:true", 1),
]

EXTRA_PDF_KOS = [
    ("K01715", "M2", "PDF_EXTRA:M2 (crotonase/enoyl-CoA hydratase)"),
    ("K00074", "M2", "PDF_EXTRA:M2 (hbd/3-hydroxybutyryl-CoA dehydrogenase)"),
    ("K00029", "M1", "EXTRA_CHECK:M1_04 (maeB NADP-malic enzyme EC 1.1.1.40)"),
    ("K14110", "M6a", "PDF_EXTRA:M6a (ehbA energy-converting hydrogenase B)"),
    ("K18005", "M6a", "PDF_EXTRA:M6a (hoxF NAD-reducing hydrogenase)"),
    ("K07782", "M7", "PDF_EXTRA:M7 (sdiA LuxR-family QS receptor)"),
    ("K13061", "M7", "PDF_EXTRA:M7 (rhlI AHL synthase)"),
    ("K18096", "M7", "EXTRA_CHECK:M7 (rhlR LuxR-family QS receptor)"),
    ("K19816", "M7", "EXTRA_CHECK:M7 (aiiA AHL lactonase)"),
]


def http_get(url: str, timeout: int = 30) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "DIET-SynCom-Pipeline/3.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def fetch_extra_kos() -> list[dict[str, str]]:
    KO_CACHE.mkdir(parents=True, exist_ok=True)
    cache_file = KO_CACHE / "step03_extra_pdf_kos.txt"
    ko_ids = [k for k, _, _ in EXTRA_PDF_KOS]
    if not cache_file.exists():
        raw = http_get("https://rest.kegg.jp/get/" + "+".join(ko_ids))
        cache_file.write_text(raw, encoding="utf-8")
    else:
        raw = cache_file.read_text(encoding="utf-8")

    parsed: dict[str, dict[str, str]] = {}
    for block in raw.split("///"):
        block = block.strip()
        if not block:
            continue
        entry = symbol = defn = ""
        ecs: list[str] = []
        for line in block.splitlines():
            if line.startswith("ENTRY"):
                m = re.search(r"(K\d{5})", line)
                if m:
                    entry = m.group(1)
            elif line.startswith("SYMBOL"):
                symbol = line.split(None, 1)[1].strip()
            elif line.startswith("NAME"):
                defn = line.split(None, 1)[1].strip()
                ecs.extend(re.findall(r"\b\d+\.\d+\.\d+\.(?:\d+|-)\b", defn))
        if entry:
            parsed[entry] = {
                "ko_id": entry,
                "kegg_symbol": symbol,
                "kegg_definition": defn,
                "kegg_ecs": ";".join(sorted(set(ecs))) or "none",
            }

    # Merge with original step03 TSV into extended file
    with STEP03_TSV.open("r", encoding="utf-8", newline="") as f:
        existing = list(csv.DictReader(f, delimiter="\t"))
    existing_ids = {r["ko_id"] for r in existing}
    added = []
    for kid, mod, src in EXTRA_PDF_KOS:
        if kid in existing_ids:
            continue
        if kid in parsed:
            row = {
                "ko_id": kid,
                "symbol": parsed[kid]["kegg_symbol"],
                "kegg_name": parsed[kid]["kegg_definition"],
                "ecs_in_ko": parsed[kid]["kegg_ecs"],
                "modules": mod,
                "marker_ids": src,
                "origin": "pdf_stage2_deep_audit",
                "status": "CONFIRMED",
            }
            existing.append(row)
            added.append(row)
        else:
            print(f"  WARN: extra KO {kid} not returned by KEGG")

    ext_path = OUT / "step03_confirmed_marker_kos_extended.tsv"
    fieldnames = ["ko_id", "symbol", "kegg_name", "ecs_in_ko", "modules", "marker_ids", "origin", "status"]
    with ext_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(existing)
    print(f"[Step 2.3 ext] Added {len(added)} newly confirmed KOs -> {ext_path.name} (total={len(existing)})")
    return added


def fetch_uniprot_refs() -> Path:
    REF_CACHE.mkdir(parents=True, exist_ok=True)
    fasta_path = REF_CACHE / "curated_et_and_marker_refs.faa"
    meta_path = REF_CACHE / "curated_et_and_marker_refs_meta.tsv"
    if fasta_path.exists() and meta_path.exists() and fasta_path.stat().st_size > 5000:
        print(f"[UniProt cache] Reusing {fasta_path.name} ({fasta_path.stat().st_size} bytes)")
        return fasta_path

    fasta_chunks: list[str] = []
    meta_rows: list[dict[str, str]] = []
    seen_acc: set[str] = set()

    for group, label, query, limit in UNIPROT_QUERIES:
        url = (
            "https://rest.uniprot.org/uniprotkb/search?"
            + urllib.parse.urlencode({
                "query": query,
                "format": "json",
                "size": str(limit),
                "fields": "accession,id,gene_names,protein_name,organism_name,length,sequence",
            })
        )
        try:
            data = json.loads(http_get(url, timeout=30))
        except Exception as e:
            print(f"  WARN UniProt query failed for {label}: {e}")
            continue
        results = data.get("results", [])
        kept = 0
        for rec in results:
            acc = rec.get("primaryAccession", "")
            seq = rec.get("sequence", {}).get("value", "")
            if not acc or not seq or acc in seen_acc:
                continue
            seen_acc.add(acc)
            genes = []
            for g in rec.get("genes", []):
                if g.get("geneName", {}).get("value"):
                    genes.append(g["geneName"]["value"])
            gene_str = genes[0] if genes else label
            pname = (
                rec.get("proteinDescription", {})
                .get("recommendedName", {})
                .get("fullName", {})
                .get("value", "")
            ) or (
                rec.get("proteinDescription", {})
                .get("submissionNames", [{}])[0]
                .get("fullName", {})
                .get("value", "protein")
            )
            org = rec.get("organism", {}).get("scientificName", "")
            header = f"{group}|{label}|{acc}|{gene_str}"
            fasta_chunks.append(f">{header} {pname} [{org}]\n{seq}\n")
            meta_rows.append({
                "ref_id": header,
                "panel_group": group,
                "panel_label": label,
                "uniprot_acc": acc,
                "gene_name": gene_str,
                "length_aa": str(len(seq)),
                "organism": org,
                "protein_name": pname,
            })
            kept += 1
        print(f"  Fetched {kept:2d} seqs for {group}:{label}")
        time.sleep(0.15)

    fasta_path.write_text("".join(fasta_chunks), encoding="utf-8")
    with meta_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["ref_id", "panel_group", "panel_label", "uniprot_acc", "gene_name", "length_aa", "organism", "protein_name"], delimiter="\t")
        w.writeheader()
        w.writerows(meta_rows)
    print(f"[UniProt] Wrote {len(meta_rows)} curated reference proteins -> {fasta_path.name}")
    return fasta_path


def parse_gff_prot_to_locus(gff_path: Path) -> dict[str, tuple[str, str]]:
    """Map protein_id -> (locus_tag, product)."""
    mapping: dict[str, tuple[str, str]] = {}
    with gff_path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            attrs = {}
            for item in parts[8].split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    attrs[k] = urllib.parse.unquote(v)
            pid = attrs.get("protein_id", "")
            lt = attrs.get("locus_tag", attrs.get("old_locus_tag", ""))
            prod = attrs.get("product", "")
            if pid:
                mapping[pid] = (lt or pid, prod)
    return mapping


def run_diamond(db_path: Path, query_faa: Path, out_tsv: Path) -> list[list[str]]:
    cmd = [
        "diamond", "blastp",
        "--db", str(db_path),
        "--query", str(query_faa),
        "--out", str(out_tsv),
        "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qlen", "slen", "qcovhsp", "scovhsp", "evalue", "bitscore",
        "--evalue", "1e-5",
        "--max-target-seqs", "3",
        "--sensitive",
        "--quiet",
    ]
    subprocess.run(cmd, check=True)
    rows = []
    if out_tsv.exists():
        with out_tsv.open("r", encoding="utf-8") as f:
            for line in f:
                if line.strip():
                    rows.append(line.rstrip("\n").split("\t"))
    return rows


def main() -> None:
    # 1. Step 2.3 extended KOs
    fetch_extra_kos()

    # 2. Fetch curated UniProt reference proteins & build DIAMOND DB
    refs_faa = fetch_uniprot_refs()
    dmnd_path = REF_CACHE / "curated_et_and_marker_refs.dmnd"
    subprocess.run(["diamond", "makedb", "--in", str(refs_faa), "--db", str(REF_CACHE / "curated_et_and_marker_refs"), "--quiet"], check=True)
    print(f"[DIAMOND] Built DB: {dmnd_path.name}")

    # Load master inventory & KO summary
    with MASTER_TSV.open("r", encoding="utf-8", newline="") as f:
        master = list(csv.DictReader(f, delimiter="\t"))
    with KO_SUM_TSV.open("r", encoding="utf-8", newline="") as f:
        ko_sum = {r["strain_code"]: r for r in csv.DictReader(f, delimiter="\t")}

    tmp_dir = REF_CACHE / "diamond_raw"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    all_hits: list[dict[str, str]] = []
    archaea_compare: list[dict[str, str]] = []
    diff_strain_hits: list[dict[str, str]] = []

    m4_m5_labels = {"McrABG_mth", "McrABG_mac", "FwdA_mth", "Ftr_mth", "Mch_mth", "Mtd_mth", "Mer_mth", "MtrAEH_mth", "HdrABC_mth", "HdrDE_mac", "FrhAGB_mth", "CdhABCDE_mac"}

    for row in master:
        code = row["strain_code"]
        domain = row["domain"]
        pgap_faa = PGAP_DIR / f"{code}.faa"
        pgap_gff = PGAP_DIR / f"{code}.gff3"
        prot_map = parse_gff_prot_to_locus(pgap_gff)

        out_raw = tmp_dir / f"{code}_pgap.tsv"
        hits = run_diamond(dmnd_path, pgap_faa, out_raw)

        pgap_m4m5_refs_found: set[str] = set()
        for h in hits:
            qseqid, sseqid, pident, length, qlen, slen, qcov, scov, evalue, bitscore = h
            lt, prod = prot_map.get(qseqid, (qseqid, ""))
            parts = sseqid.split("|")
            group = parts[0] if len(parts) > 0 else ""
            label = parts[1] if len(parts) > 1 else ""
            acc = parts[2] if len(parts) > 2 else ""
            gene = parts[3] if len(parts) > 3 else ""
            rec = {
                "strain_code": code,
                "domain": domain,
                "ko_strain_match": ko_sum[code]["strain_match_status"],
                "locus_tag": lt,
                "protein_id": qseqid,
                "pgap_product": prod,
                "panel_group": group,
                "panel_label": label,
                "ref_uniprot": acc,
                "ref_gene": gene,
                "pident": pident,
                "aln_len": length,
                "qlen": qlen,
                "slen": slen,
                "qcovhsp": qcov,
                "scovhsp": scov,
                "evalue": evalue,
                "bitscore": bitscore,
            }
            # Keep solid homologs (scov>=40 or pident>=25) for main summary; store all e<=1e-5
            all_hits.append(rec)
            if float(pident) >= 25.0 and float(scov) >= 40.0:
                if label in m4_m5_labels:
                    pgap_m4m5_refs_found.add(f"{label}:{gene}")
            if ko_sum[code]["strain_match_status"] == "SAME_SPECIES_DIFF_STRAIN" and float(pident) >= 30.0 and float(scov) >= 50.0:
                diff_strain_hits.append(rec)

        # Step 2.1 PDF requirement: compare PGAP vs Prodigal marker recovery on the 12 Archaea!
        if domain == "d__Archaea":
            prod_faa = PRODIGAL_DIR / f"{code}.faa"
            out_prod = tmp_dir / f"{code}_prodigal.tsv"
            p_hits = run_diamond(dmnd_path, prod_faa, out_prod)
            prod_m4m5_refs_found: set[str] = set()
            for h in p_hits:
                sseqid, pident, scov = h[1], float(h[2]), float(h[7])
                parts = sseqid.split("|")
                label = parts[1] if len(parts) > 1 else ""
                gene = parts[3] if len(parts) > 3 else ""
                if pident >= 25.0 and scov >= 40.0 and label in m4_m5_labels:
                    prod_m4m5_refs_found.add(f"{label}:{gene}")
            only_pgap = sorted(pgap_m4m5_refs_found - prod_m4m5_refs_found)
            only_prod = sorted(prod_m4m5_refs_found - pgap_m4m5_refs_found)
            winner = "PGAP" if len(pgap_m4m5_refs_found) >= len(prod_m4m5_refs_found) else "PRODIGAL"
            archaea_compare.append({
                "strain_code": code,
                "canonical_organism_name": row["canonical_organism_name"],
                "pgap_m4m5_markers": str(len(pgap_m4m5_refs_found)),
                "prodigal_m4m5_markers": str(len(prod_m4m5_refs_found)),
                "only_in_pgap": ";".join(only_pgap) or "none",
                "only_in_prodigal": ";".join(only_prod) or "none",
                "fewer_missing_winner": winner,
            })

    # Write outputs
    out_all = OUT / "step04_et_screens" / "diamond_et_and_marker_hits.tsv"
    fieldnames = [
        "strain_code", "domain", "ko_strain_match", "locus_tag", "protein_id",
        "pgap_product", "panel_group", "panel_label", "ref_uniprot", "ref_gene",
        "pident", "aln_len", "qlen", "slen", "qcovhsp", "scovhsp", "evalue", "bitscore",
    ]
    with out_all.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(all_hits)

    # Filtered high-confidence DIET homologs TSV
    diet_hi = [
        h for h in all_hits
        if h["panel_group"] in {"DIET_CYT", "DIET_PILA", "DIET_RNF"}
        and float(h["pident"]) >= 25.0 and float(h["scovhsp"]) >= 40.0
    ]
    out_diet = OUT / "step04_et_screens" / "diamond_diet_homologs.tsv"
    with out_diet.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(diet_hi)

    out_arch = OUT / "step01_pgap_vs_prodigal_archaea_markers.tsv"
    with out_arch.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["strain_code", "canonical_organism_name", "pgap_m4m5_markers", "prodigal_m4m5_markers", "only_in_pgap", "only_in_prodigal", "fewer_missing_winner"],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(archaea_compare)

    out_diff = OUT / "step02_diff_strain_diamond_verification.tsv"
    with out_diff.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(diff_strain_hits)

    # Summary printouts
    print(f"\n[Step 2.4 DIAMOND] Total hits (e<=1e-5): {len(all_hits)} -> {out_all.name}")
    print(f"[Step 2.4 DIAMOND] High-conf DIET homologs (pident>=25%, scov>=40%): {len(diet_hi)} -> {out_diet.name}")
    print("\n=== Step 2.1: PGAP vs Prodigal Archaeal M4/M5 Marker Recovery ===")
    for a in archaea_compare:
        print(f"  {a['strain_code']:<4} PGAP={a['pgap_m4m5_markers']:>2} | Prodigal={a['prodigal_m4m5_markers']:>2} | winner={a['fewer_missing_winner']} | only_pgap={a['only_in_pgap']} | only_prod={a['only_in_prodigal']}")

    print("\n=== Top DIET Outer-Surface Cytochrome / PilA DIAMOND Hits ===")
    by_strain: dict[str, set[str]] = defaultdict(set)
    for h in diet_hi:
        if h["panel_group"] in {"DIET_CYT", "DIET_PILA"} and float(h["pident"]) >= 30.0:
            by_strain[h["strain_code"]].add(f"{h['ref_gene']}({h['panel_label'].split('_')[1]}:{float(h['pident']):.0f}%)")
    for s in sorted(by_strain):
        print(f"  {s:<4}: {', '.join(sorted(by_strain[s]))}")

    print("\n=== M1 2.1.3.1 (methylmalonyl-CoA carboxyltransferase) DIAMOND Hits (pident>=25, scov>=40) ===")
    for h in all_hits:
        if h["panel_label"] == "MmcT_2.1.3.1_pfr" and float(h["pident"]) >= 25.0 and float(h["scovhsp"]) >= 40.0:
            print(f"  {h['strain_code']:<4} {h['locus_tag']} ({h['pgap_product']}) -> {h['ref_uniprot']} {h['pident']}% scov={h['scovhsp']}% e={h['evalue']}")

    print(f"\n[Step 2.2 diff-strain] Local PGAP DIAMOND hits (pident>=30%, scov>=50%): {len(diff_strain_hits)} -> {out_diff.name}")


if __name__ == "__main__":
    main()
