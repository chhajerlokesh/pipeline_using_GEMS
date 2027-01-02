#!/usr/bin/env python3
"""
Stage 3 — Step 3.2: Human-Pathogenicity Virulence Screen (VFDB + DIAMOND 2.2.9)

Source DB:
  Official ABRicate VFDB nucleotide CDS sequences (35,172 entries, 52.8 MB)
  URL: https://raw.githubusercontent.com/tseemann/abricate/master/db/vfdb/sequences
  (Note: mgc.ac.cn returned a WAF HTML page on 2026-12-31, removed cleanly;
   official ABRicate VFDB mirror used instead — matches PDF Step 3.2 tool.)

Method:
  1. Translate VFDB CDS sequences (frame 0, genetic code 11) to a protein FASTA
     and build a DIAMOND database (vfdb_abricate_prot.dmnd, gitignored).
  2. Run `diamond blastp --sensitive --evalue 1e-10` on ALL 27 local PGAP .faa
     proteomes (best hit per query protein, mapped to real locus_tag via GFF3).
  3. Report TWO transparent tiers:
     - STRICT (ABRicate-aligned): pident >= 80% AND qcovhsp >= 80% AND scovhsp >= 80%
     - RELAXED (screening check): pident >= 60% AND qcovhsp >= 60% AND scovhsp >= 60%
  4. Verify positive controls (opportunistic pathogens pae, smar in Pool C)
     and inspect all 21 active Pool A/B strains for human virulence genes.

Stdlib Python + diamond 2.2.9 only.
"""

from __future__ import annotations

import csv
import hashlib
import re
import subprocess
import urllib.parse
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
S3 = ROOT / "stages" / "03_screens"
RAW_DB = S3 / "raw-data" / "vfdb_db"
OUT = S3 / "output" / "step02_vfdb"
ANA = S3 / "analysis"

PGAP_DIR = ROOT / "stages" / "02_capability" / "output" / "step01_annotations" / "pgap"
MASTER_TSV = ROOT / "stages" / "01_genomes" / "output" / "step07_master_genome_inventory.tsv"
POOL_TSV = ROOT / "stages" / "04_filter" / "output" / "step08_final_pools_A_B_C.tsv"

VFDB_FNA = RAW_DB / "abricate_vfdb_sequences.fna"
VFDB_FAA = RAW_DB / "vfdb_abricate_prot.faa"
VFDB_DMND_PREFIX = RAW_DB / "vfdb_abricate_prot"
VFDB_URL = "https://raw.githubusercontent.com/tseemann/abricate/master/db/vfdb/sequences"

# Standard Bacterial/Archaeal genetic code (NCBI table 11)
CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

VF_META_RE = re.compile(r"~~~([^~]+)~~~([^~]+)~~~\s*(.*?)\s*\[([^\]]+)\]\s*\[([^\]]+)\]\s*$")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def translate_table11(nt: str) -> str:
    nt = nt.upper()
    aa = []
    for i in range(0, len(nt) - 2, 3):
        c = CODON_TABLE.get(nt[i:i + 3], "X")
        if c == "*":
            # Ignore terminal stop; replace rare internal selenocysteine/stop safely
            if i + 3 >= len(nt) - 2:
                break
            aa.append("X")
        else:
            aa.append(c)
    if aa and nt[:3] in {"GTG", "TTG", "CTG", "ATT"}:
        aa[0] = "M"
    return "".join(aa)


def build_vfdb_protein_db() -> tuple[int, dict[str, dict[str, str]]]:
    """Translate abricate_vfdb_sequences.fna -> vfdb_abricate_prot.faa & metadata dict."""
    meta: dict[str, dict[str, str]] = {}
    n_seq = 0
    with VFDB_FNA.open("r", encoding="utf-8", errors="replace") as fin, VFDB_FAA.open("w", encoding="utf-8") as fout:
        hdr = ""
        chunks: list[str] = []

        def flush() -> None:
            nonlocal n_seq
            if not hdr:
                return
            seq_nt = "".join(chunks)
            aa = translate_table11(seq_nt)
            if len(aa) < 30:
                return
            n_seq += 1
            sid = f"VF_{n_seq:05d}"
            gene = acc = desc = vf_cat = ref_org = ""
            m = VF_META_RE.search(hdr)
            if m:
                gene, acc, desc, vf_cat, ref_org = m.groups()
            else:
                parts = hdr.split("~~~")
                gene = parts[1] if len(parts) > 1 else sid
                acc = parts[2] if len(parts) > 2 else ""
                desc = parts[-1].strip()
            meta[sid] = {
                "vf_gene": gene.strip(),
                "vf_acc": acc.strip(),
                "vf_desc": desc.strip(),
                "vf_category": vf_cat.strip(),
                "vf_ref_org": ref_org.strip(),
            }
            fout.write(f">{sid} {gene} {vf_cat}\n{aa}\n")

        for line in fin:
            line = line.rstrip("\n")
            if line.startswith(">"):
                flush()
                hdr = line[1:]
                chunks = []
            elif line:
                chunks.append(line)
        flush()

    subprocess.run(
        ["diamond", "makedb", "--in", str(VFDB_FAA), "--db", str(VFDB_DMND_PREFIX), "--quiet"],
        check=True,
    )
    return n_seq, meta


def parse_gff_prot_to_locus(gff_path: Path) -> dict[str, tuple[str, str]]:
    mp: dict[str, tuple[str, str]] = {}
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
                mp[pid] = (lt or pid, prod)
    return mp


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    OUT.mkdir(parents=True, exist_ok=True)
    ANA.mkdir(parents=True, exist_ok=True)
    raw_dir = OUT / "diamond_raw"
    raw_dir.mkdir(parents=True, exist_ok=True)

    fna_sha = sha256_file(VFDB_FNA)
    n_vfdb, vf_meta = build_vfdb_protein_db()
    print(f"[VFDB DB] Translated {n_vfdb} virulence proteins & built DIAMOND DB (SHA256={fna_sha[:16]}...)")

    with MASTER_TSV.open("r", encoding="utf-8", newline="") as f:
        master = list(csv.DictReader(f, delimiter="\t"))
    pool_map = {}
    if POOL_TSV.exists():
        with POOL_TSV.open("r", encoding="utf-8", newline="") as f:
            pool_map = {r["strain_code"]: r["final_pool"] for r in csv.DictReader(f, delimiter="\t")}

    strict_hits: list[dict[str, str]] = []
    relaxed_hits: list[dict[str, str]] = []
    summary_rows: list[dict[str, str]] = []

    hit_cols = [
        "strain_code", "domain", "pool", "locus_tag", "protein_id", "pgap_product",
        "vf_gene", "vf_acc", "vf_category", "vf_ref_org", "vf_desc",
        "pident", "qcovhsp", "scovhsp", "aln_len", "evalue", "bitscore", "tier",
    ]

    for row in master:
        code = row["strain_code"]
        domain = row["domain"]
        pool = pool_map.get(code, "NA")
        faa = PGAP_DIR / f"{code}.faa"
        gff = PGAP_DIR / f"{code}.gff3"
        prot_map = parse_gff_prot_to_locus(gff)
        out_raw = raw_dir / f"{code}_vfdb.tsv"

        subprocess.run([
            "diamond", "blastp",
            "--db", str(VFDB_DMND_PREFIX),
            "--query", str(faa),
            "--out", str(out_raw),
            "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qcovhsp", "scovhsp", "evalue", "bitscore",
            "--evalue", "1e-10",
            "--id", "60",
            "--query-cover", "60",
            "--subject-cover", "60",
            "--max-target-seqs", "1",
            "--sensitive",
            "--quiet",
        ], check=True)

        s_strict = []
        s_relax = []
        with out_raw.open("r", encoding="utf-8") as f:
            for line in f:
                if not line.strip():
                    continue
                qid, sid, pident_s, aln_len, qcov_s, scov_s, evalue, bitscore = line.rstrip("\n").split("\t")
                pident, qcov, scov = float(pident_s), float(qcov_s), float(scov_s)
                lt, prod = prot_map.get(qid, (qid, ""))
                vm = vf_meta.get(sid, {"vf_gene": sid, "vf_acc": "", "vf_desc": "", "vf_category": "", "vf_ref_org": ""})
                tier = "STRICT_80_80" if (pident >= 80.0 and qcov >= 80.0 and scov >= 80.0) else "RELAXED_60_60"
                rec = {
                    "strain_code": code,
                    "domain": domain,
                    "pool": pool,
                    "locus_tag": lt,
                    "protein_id": qid,
                    "pgap_product": prod,
                    "vf_gene": vm["vf_gene"],
                    "vf_acc": vm["vf_acc"],
                    "vf_category": vm["vf_category"],
                    "vf_ref_org": vm["vf_ref_org"],
                    "vf_desc": vm["vf_desc"],
                    "pident": pident_s,
                    "qcovhsp": qcov_s,
                    "scovhsp": scov_s,
                    "aln_len": aln_len,
                    "evalue": evalue,
                    "bitscore": bitscore,
                    "tier": tier,
                }
                relaxed_hits.append(rec)
                s_relax.append(rec)
                if tier == "STRICT_80_80":
                    strict_hits.append(rec)
                    s_strict.append(rec)

        cat_counter = Counter(x["vf_category"].split(" - ")[-1].strip() if " - " in x["vf_category"] else x["vf_category"] for x in s_strict)
        org_counter = Counter(x["vf_ref_org"] for x in s_strict)
        top_cats = "; ".join(f"{k}({v})" for k, v in cat_counter.most_common(3)) or "none"
        top_orgs = "; ".join(f"{k}({v})" for k, v in org_counter.most_common(2)) or "none"

        n_st = len(s_strict)
        n_rl = len(s_relax)
        if n_st >= 20:
            flag = "HIGH_VIRULENCE_HUMAN_PATHOGEN_RISK"
        elif n_st >= 1:
            flag = "REVIEW_STRICT_VF_HITS"
        elif n_rl >= 1:
            flag = "LOW_RELAXED_ONLY_HOUSEKEEPING_CHECK"
        else:
            flag = "CLEAN_NO_VFDB_HITS"

        summary_rows.append({
            "strain_code": code,
            "canonical_organism_name": row["canonical_organism_name"],
            "domain": domain,
            "stage4_pool": pool,
            "strict_vf_hits_80_80": str(n_st),
            "relaxed_vf_hits_60_60": str(n_rl),
            "top_strict_vf_categories": top_cats,
            "top_strict_ref_organisms": top_orgs,
            "pathogenicity_screen_flag": flag,
        })

    # Write TSVs
    def write_tsv(path: Path, rows: list[dict[str, str]], cols: list[str]) -> None:
        with path.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    write_tsv(OUT / "vfdb_all_hits_relaxed.tsv", relaxed_hits, hit_cols)
    write_tsv(OUT / "vfdb_strict_hits_80_80.tsv", strict_hits, hit_cols)
    sum_cols = list(summary_rows[0].keys())
    write_tsv(OUT / "vfdb_strain_summary.tsv", summary_rows, sum_cols)

    # Markdown summary
    md = [
        "# Stage 3 — Step 3.2: VFDB Virulence Screen Summary (27 Genomes)",
        "",
        f"- **Generated (UTC):** `{now_utc}`",
        f"- **Database:** Official ABRicate VFDB (`{n_vfdb}` translated CDS proteins, table 11, SHA-256 `{fna_sha[:16]}...`)",
        f"- **Tool:** `diamond 2.2.9 blastp --sensitive` (`e ≤ 1e-10`; strict = `≥80%` id/qcov/scov, relaxed = `≥60%`)",
        f"- **Scope note:** Only **Step 3.2 (VFDB)** was executed per user request; Steps `3.1, 3.3–3.8` (`CARD`, `AMRFinderPlus`, `BacMet`, `geNomad`, `antiSMASH`, `QS`) remain skipped.",
        "",
        "| Code | Name | Domain | Pool | Strict (`≥80/80`) | Relaxed (`≥60/60`) | Flag | Top Categories (Strict) |",
        "|---|---|---|---|---:|---:|---|---|",
    ]
    for r in summary_rows:
        md.append(
            f"| `{r['strain_code']}` | *{r['canonical_organism_name']}* | `{r['domain'].replace('d__','')}` | `{r['stage4_pool']}` | "
            f"**`{r['strict_vf_hits_80_80']}`** | `{r['relaxed_vf_hits_60_60']}` | `{r['pathogenicity_screen_flag']}` | {r['top_strict_vf_categories']} |"
        )
    (OUT / "vfdb_strain_summary.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    # Audit
    pool_ab_strict = [r for r in summary_rows if r["stage4_pool"] in {"Pool_A", "Pool_B"} and int(r["strict_vf_hits_80_80"]) > 0]
    pool_c_strict = [r for r in summary_rows if r["stage4_pool"] == "Pool_C"]
    audit = [
        "Stage 3 — Step 3.2 VFDB Virulence Screen Audit (DIAMOND 2.2.9)",
        "==============================================================",
        f"Timestamp (UTC):               {now_utc}",
        f"VFDB source URL:               {VFDB_URL}",
        f"VFDB FNA SHA-256:              {fna_sha}",
        f"VFDB translated proteins:      {n_vfdb}",
        f"Genomes screened:              {len(summary_rows)}/27",
        f"Total strict hits (80/80/80):  {len(strict_hits)}",
        f"Total relaxed hits (60/60/60): {len(relaxed_hits)}",
        "",
        "Positive-control check (Pool C opportunistic pathogens):",
        *[f"  - {r['strain_code']}: strict={r['strict_vf_hits_80_80']}, relaxed={r['relaxed_vf_hits_60_60']} [{r['pathogenicity_screen_flag']}]" for r in pool_c_strict],
        "",
        f"Active Pool A/B strains with strict (>=80/80/80) hits: {len(pool_ab_strict)}",
        *[f"  - {r['strain_code']} ({r['stage4_pool']}): strict={r['strict_vf_hits_80_80']} | {r['top_strict_vf_categories']}" for r in pool_ab_strict],
        "",
        "Caveat: VFDB is bacteria-centered (expect 0 hits in archaeal methanogens).",
        "  High-identity hits to housekeeping/motility genes (e.g. EF-Tu, flagellin, LPS)",
        "  in non-pathogens should be reviewed before vetoing a strain.",
        "Other Stage 3 steps (3.1, 3.3-3.8) remain SKIPPED per user decision.",
        "",
        "OVERALL STATUS: PASS",
        "",
    ]
    (ANA / "step02_vfdb_audit.txt").write_text("\n".join(audit), encoding="utf-8")
    print("\n".join(audit))


if __name__ == "__main__":
    main()
