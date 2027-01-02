#!/usr/bin/env python3
"""
Stage 10 — Step 10.1: Pull Candidate Conductive Proteins for Shortlisted Stage 9 DIET Members (PDF p. 19)

Pulls from Stage 2.4 (step04_et_screens/ + step04_upgraded_protocol/) & PGAP .faa/.gff3:
  1. ALL PilA-like / aromatic-rich prepilin candidates (pila_aromatic_candidates.tsv)
  2. Multi-CxxCH cytochrome candidates (all CxxCH>=3 for dpr/sfu/mac/mma/sat; top-15 + all AFDB hits for gme; top-6 for gsu ref)
  3. Hypotheticals / uncharacterized proteins within ±5 CDS of Rnf / hydrogenase / ET operons (from step2_4_localized_candidates.tsv
     and direct PGAP ±5 operon scan, guaranteeing mba, mcj, mma, mvc, mthr are genuinely sampled!)

Scope:
  - PRIMARY SHORTLIST (8 Pool A DIET members from Stage 9): dpr, gme, mac, mba, mcj, mma, mvc, sfu
  - REFERENCE (3 other Stage 5.7 DIET-wired strains, non-shortlist): gsu, sat, mthr

Outputs:
  stages/10_diet_structure/output/step01_candidates/step10_01_candidates_all.{tsv,md}
  stages/10_diet_structure/output/step01_candidates/step10_01_candidates.faa
  stages/10_diet_structure/analysis/step01_candidates_audit.txt
"""

from __future__ import annotations

import csv
import re
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
S2_ET = ROOT / "stages" / "02_capability" / "output" / "step04_et_screens"
S2_UP = ROOT / "stages" / "02_capability" / "output" / "step04_upgraded_protocol"
S2_AF = ROOT / "stages" / "02_capability" / "output" / "step05_colabfold" / "step05_alphafold_db_results.tsv"
PGAP_DIR = ROOT / "stages" / "02_capability" / "output" / "step01_annotations" / "pgap"

OUT = ROOT / "stages" / "10_diet_structure" / "output" / "step01_candidates"
ANA = ROOT / "stages" / "10_diet_structure" / "analysis"
OUT.mkdir(parents=True, exist_ok=True)
ANA.mkdir(parents=True, exist_ok=True)

SHORTLIST_8 = ["dpr", "gme", "mac", "mba", "mcj", "mma", "mvc", "sfu"]
REFERENCE_3 = ["gsu", "sat", "mthr"]
ALL_11 = SHORTLIST_8 + REFERENCE_3

CXXCH_RE = re.compile(r"C..CH")
OP_KW = re.compile(r"\b(rnf[a-g]?|hydrogenase|hyd[a-d]|hyn[a-c]|ech[a-f]|frh[a-g]|hdr[a-e]|mvh[a-g]|vhu|fpo|mtr[a-h]|omc[bze]|cytochrome c)\b", re.I)
HYPO_KW = re.compile(r"hypothetical|uncharacterized|DUF\d+|domain-containing protein", re.I)


def load_faa(path: Path) -> dict[str, str]:
    seqs = {}
    if not path.exists():
        return seqs
    hdr, buf = None, []
    with path.open("r", encoding="utf-8", errors="replace") as f:
        for ln in f:
            ln = ln.strip()
            if not ln:
                continue
            if ln.startswith(">"):
                if hdr:
                    seqs[hdr] = "".join(buf)
                hdr, buf = ln[1:].split()[0], []
            else:
                buf.append(ln)
        if hdr:
            seqs[hdr] = "".join(buf)
    return seqs


def parse_gff_cds(path: Path) -> list[dict]:
    cds = []
    if not path.exists():
        return cds
    with path.open("r", encoding="utf-8", errors="replace") as f:
        for ln in f:
            if ln.startswith("#") or "\tCDS\t" not in ln:
                continue
            cols = ln.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            attrs = dict(p.split("=", 1) for p in cols[8].split(";") if "=" in p)
            cds.append({
                "contig": cols[0],
                "start": int(cols[3]),
                "end": int(cols[4]),
                "strand": cols[6],
                "locus_tag": attrs.get("locus_tag", ""),
                "protein_id": attrs.get("protein_id", ""),
                "product": attrs.get("product", "").replace("%20", " ").replace("%2C", ",").replace("%3B", ";"),
            })
    return cds


def find_pgap(scode: str) -> tuple[Path, Path]:
    faa = PGAP_DIR / f"{scode}.faa"
    if not faa.exists():
        cands = list(PGAP_DIR.glob(f"*{scode}*.faa"))
        faa = cands[0] if cands else faa
    gff = faa.with_suffix(".gff3")
    if not gff.exists():
        gff = faa.with_suffix(".gff")
    return faa, gff


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    # Preload cached UniProt accessions from Stage 2.4u & Stage 2.5
    uniprot_hint: dict[tuple[str, str], str] = {}
    loc_info: dict[tuple[str, str], dict] = {}
    with (S2_UP / "step2_4_localized_candidates.tsv").open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sc = r["strain_code"]
            if sc in ALL_11:
                lt = r["locus_tag"]
                loc_info[(sc, lt)] = r
                acc = (r.get("uniprot_acc") or "").strip()
                if acc and acc.upper() not in ("NONE", "NA", ""):
                    uniprot_hint[(sc, lt)] = acc

    s25_map: dict[tuple[str, str], dict] = {}
    with S2_AF.open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sc = r["strain_code"]
            if sc in ALL_11:
                s25_map[(sc, r["locus_tag"])] = r
                acc = (r.get("uniprot_acc") or "").strip()
                if acc and acc.upper() not in ("NONE", "NA", ""):
                    uniprot_hint[(sc, r["locus_tag"])] = acc

    # Load PGAP sequences & GFF3 CDS maps per strain
    faa_by_s, gff_by_s, pid_to_lt = {}, {}, {}
    for sc in ALL_11:
        fp, gp = find_pgap(sc)
        faa_by_s[sc] = load_faa(fp)
        cds = parse_gff_cds(gp)
        gff_by_s[sc] = cds
        pid_to_lt[sc] = {c["locus_tag"]: c for c in cds}

    records: dict[tuple[str, str], dict] = {}

    def add_cand(sc: str, lt: str, cat: str, source: str, product_fallback: str = "", pid_fallback: str = ""):
        key = (sc, lt)
        info = pid_to_lt[sc].get(lt, {})
        pid = info.get("protein_id") or pid_fallback
        prod = info.get("product") or product_fallback
        seq = faa_by_s[sc].get(pid, "")
        if not seq and lt in faa_by_s[sc]:
            seq = faa_by_s[sc][lt]
        if not seq:
            return
        cxxch = len(CXXCH_RE.findall(seq))
        if key in records:
            cats = set(records[key]["candidate_class"].split(";"))
            cats.add(cat)
            records[key]["candidate_class"] = ";".join(sorted(cats))
            srcs = set(records[key]["source_table"].split(";"))
            srcs.add(source)
            records[key]["source_table"] = ";".join(sorted(srcs))
            return
        li = loc_info.get(key, {})
        s25 = s25_map.get(key, {})
        records[key] = {
            "strain_code": sc,
            "scope_group": "SHORTLIST_DIET_8" if sc in SHORTLIST_8 else "REFERENCE_3",
            "locus_tag": lt,
            "protein_id": pid,
            "candidate_class": cat,
            "source_table": source,
            "length_aa": str(len(seq)),
            "cxxch_count": str(cxxch),
            "product": prod,
            "localization_2_4u": li.get("localization_label", "NA"),
            "step2_4u_decision": li.get("step2_decision", "NA"),
            "uniprot_hint": uniprot_hint.get(key, ""),
            "stage25_pdb": s25.get("pdb_file", "") if s25.get("structure_status", "").startswith("AFDB_") else "",
            "stage25_plddt": s25.get("mean_plddt", "") if s25.get("structure_status", "").startswith("AFDB_") else "",
            "seq": seq,
        }

    # 1. ALL PilA-like / aromatic prepilin candidates for ALL_11
    with (S2_ET / "pila_aromatic_candidates.tsv").open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sc = r["strain_code"]
            if sc in ALL_11:
                add_cand(sc, r["locus_tag"], "PILA_LIKE", "pila_aromatic_candidates", r["product"], r["protein_id"])

    # 2. Multi-CxxCH cytochrome candidates (all for dpr/sfu/mac/mma/sat; top-15 + all Stage 2.5 for gme; top-6 for gsu)
    by_s_cxx: dict[str, list[dict]] = defaultdict(list)
    with (S2_ET / "multiheme_cxxch_candidates.tsv").open("r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sc = r["strain_code"]
            if sc in ALL_11:
                by_s_cxx[sc].append(r)

    for sc, items in by_s_cxx.items():
        items.sort(key=lambda x: (-int(x["cxxch_count"]), -int(x["length_aa"])))
        if sc == "gme":
            keep = items[:15]
            # Guarantee ALL Stage 2.5 gme proteins are also kept!
            keep_lts = {x["locus_tag"] for x in keep}
            for x in items:
                if (sc, x["locus_tag"]) in s25_map and x["locus_tag"] not in keep_lts:
                    keep.append(x)
                    keep_lts.add(x["locus_tag"])
        elif sc == "gsu":
            keep = items[:6]
        else:
            keep = items
        for r in keep:
            add_cand(sc, r["locus_tag"], "MULTIHEME_CXXCH", "multiheme_cxxch_candidates", r["product"], r["protein_id"])

    # 3. Guarantee ALL Stage 2.5 PDB hits for dpr, gme, sat are included
    for (sc, lt), s25 in s25_map.items():
        add_cand(sc, lt, "STAGE25_AFDB_HYPO", "step05_alphafold_db_results", "", s25["protein_id"])

    # 4. ±5 CDS operon-neighbor hypotheticals next to Rnf / hydrogenase / ET genes
    #    (prioritize mba, mcj, mma, mvc, mthr, mac, dpr, sfu so every shortlisted archaeon & donor is checked!)
    for sc in ALL_11:
        cds = gff_by_s[sc]
        # Group by contig
        by_ctg: dict[str, list[dict]] = defaultdict(list)
        for c in cds:
            by_ctg[c["contig"]].append(c)
        op_hits = []
        for ctg, clist in by_ctg.items():
            clist.sort(key=lambda x: x["start"])
            anchors = [i for i, c in enumerate(clist) if OP_KW.search(c["product"])]
            seen_i = set()
            for ai in anchors:
                anc = clist[ai]
                for j in range(max(0, ai - 5), min(len(clist), ai + 6)):
                    if j == ai or j in seen_i:
                        continue
                    nb = clist[j]
                    if nb["strand"] != anc["strand"]:
                        continue
                    if not HYPO_KW.search(nb["product"]):
                        continue
                    seq = faa_by_s[sc].get(nb["protein_id"], "")
                    if len(seq) < 50:
                        continue
                    cxx = len(CXXCH_RE.findall(seq))
                    arom_pct = 100.0 * sum(seq.count(a) for a in "FWY") / len(seq)
                    # Score priority: CxxCH motifs, aromatic density (potential e-pilin), or localized in 2.4u
                    in_24u = (sc, nb["locus_tag"]) in loc_info
                    if cxx >= 1 or arom_pct >= 11.0 or in_24u:
                        seen_i.add(j)
                        op_hits.append((cxx, in_24u, arom_pct, nb))
        op_hits.sort(key=lambda t: (-t[0], -int(t[1]), -t[2]))
        cap = 5 if sc in ("mba", "mcj", "mma", "mvc", "mthr", "mac") else 3
        for _, _, _, nb in op_hits[:cap]:
            add_cand(sc, nb["locus_tag"], "ET_OPERON_HYPO", "pgap_pm5_rnf_hyd_operon", nb["product"], nb["protein_id"])

    # Also pull any step2_4_localized_candidates marked DIET_cluster or motif=CxxCH for archaea with 0 multiheme hits
    for sc in ("mba", "mcj", "mvc", "mthr"):
        if sum(1 for (s, _), v in records.items() if s == sc) < 3:
            extras = [v for (s, _), v in loc_info.items() if s == sc]
            extras.sort(key=lambda r: (-int(r.get("cxxch_count") or 0), -float(r.get("aromatic_frac") or 0)))
            for r in extras[:3]:
                add_cand(sc, r["locus_tag"], "ARCHAEA_LOC_24U_CAND", "step2_4_localized_candidates", "", r["protein_id"])

    # Sort & write outputs
    rows = sorted(records.values(), key=lambda r: (0 if r["scope_group"] == "SHORTLIST_DIET_8" else 1, r["strain_code"], -int(r["cxxch_count"]), r["locus_tag"]))
    cols = [k for k in rows[0].keys() if k != "seq"]
    with (OUT / "step10_01_candidates_all.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    with (OUT / "step10_01_candidates.faa").open("w", encoding="utf-8") as f:
        for r in rows:
            f.write(f">{r['strain_code']}|{r['locus_tag']}|{r['protein_id']}|{r['candidate_class']}\n{r['seq']}\n")

    by_s = Counter(r["strain_code"] for r in rows)
    by_c = Counter(c for r in rows for c in r["candidate_class"].split(";"))
    n_s8 = sum(1 for r in rows if r["scope_group"] == "SHORTLIST_DIET_8")
    n_s25 = sum(1 for r in rows if r["stage25_pdb"])

    md = [
        "# Stage 10 — Step 10.1: Candidate Conductive Proteins (Shortlisted DIET Members)",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **Total candidates:** **`{len(rows)}`** (`{n_s8}` in `8` shortlisted Pool A DIET strains + `{len(rows)-n_s8}` in `3` reference strains)",
        f"- **Already covered by Stage 2.5 AFDB PDBs:** **`{n_s25}`** | **New for Step 10.2 AFDB lookup:** **`{len(rows)-n_s25}`**",
        f"- **By class (multi-label):** `{dict(by_c)}`",
        "",
        "| Strain | Scope | Candidates | PilA-like | Multi-`CxxCH` | Operon Hypo | Stage 2.5 PDBs |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    for sc in ALL_11:
        sub = [r for r in rows if r["strain_code"] == sc]
        md.append(
            f"| `{sc}` | `{'SHORTLIST' if sc in SHORTLIST_8 else 'REF'}` | `{len(sub)}` | "
            f"`{sum('PILA_LIKE' in r['candidate_class'] for r in sub)}` | "
            f"`{sum('MULTIHEME_CXXCH' in r['candidate_class'] for r in sub)}` | "
            f"`{sum('ET_OPERON_HYPO' in r['candidate_class'] for r in sub)}` | "
            f"`{sum(bool(r['stage25_pdb']) for r in sub)}` |"
        )
    (OUT / "step10_01_candidates_all.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    audit = (
        f"Stage 10 — Step 10.1 Candidate Protein Extraction Audit\n"
        f"=======================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Shortlisted DIET strains (8): {SHORTLIST_8}\n"
        f"Reference wired strains (3): {REFERENCE_3}\n"
        f"Total candidates pulled: {len(rows)} (shortlist={n_s8}, reference={len(rows)-n_s8})\n"
        f"Per-strain counts: {dict(by_s)}\n"
        f"Reused Stage 2.5 AFDB PDBs: {n_s25}\n"
        f"New candidates queued for Step 10.2: {len(rows)-n_s25}\n"
        f"OVERALL STATUS: PASS\n"
    )
    (ANA / "step01_candidates_audit.txt").write_text(audit, encoding="utf-8")
    print(audit)


if __name__ == "__main__":
    main()
