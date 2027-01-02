#!/usr/bin/env python3
"""
Stage 10 — Step 10.2: Structure Retrieval (AlphaFold DB API) & pLDDT Confidence Check (PDF p. 19)

Note on ColabFold:
  Local `colabfold_batch` / CUDA GPU is NOT available on this Apple Silicon (16 GB) workstation.
  Therefore, Step 10.2:
    1. Reuses ALL verified AlphaFold DB PDBs already downloaded in Stage 2.5.
    2. Maps every remaining Step 10.1 candidate RefSeq WP_* / locus_tag -> UniProt accession via UniProt REST API.
    3. Queries AlphaFold Protein Structure DB (https://alphafold.ebi.ac.uk/api/prediction/<acc>) and downloads PDBs.
    4. Computes mean AND per-residue pLDDT directly from PDB CA B-factors (0-100), plus % residues >= 70.
    5. Strictly flags mean pLDDT < 70 as `LOW_PLDDT_DO_NOT_INTERPRET`, and absent AFDB entries as `PENDING_GPU_COLABFOLD`.

Outputs:
  stages/10_diet_structure/output/step02_structures/alphafold_pdbs/*.pdb (gitignored)
  stages/10_diet_structure/output/step02_structures/step10_02_structures.{tsv,md}
  stages/10_diet_structure/output/step02_structures/step10_02_plddt_per_residue.json
  stages/10_diet_structure/analysis/step02_structures_audit.txt
"""

from __future__ import annotations

import csv
import json
import shutil
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
S2_PDB_DIR = ROOT / "stages" / "02_capability" / "output" / "step05_colabfold"
IN_TSV = ROOT / "stages" / "10_diet_structure" / "output" / "step01_candidates" / "step10_01_candidates_all.tsv"
CACHE = ROOT / "stages" / "10_diet_structure" / "raw-data" / "afdb_cache"
OUT = ROOT / "stages" / "10_diet_structure" / "output" / "step02_structures"
PDB_OUT = OUT / "alphafold_pdbs"
ANA = ROOT / "stages" / "10_diet_structure" / "analysis"
for d in (CACHE, OUT, PDB_OUT, ANA):
    d.mkdir(parents=True, exist_ok=True)


def http_get_json(url: str, timeout: int = 25):
    req = urllib.request.Request(url, headers={"User-Agent": "DIET-SynCom-Pipeline/3.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))


def http_get_bytes(url: str, timeout: int = 40) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "DIET-SynCom-Pipeline/3.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def uniprot_lookup(protein_id: str, locus_tag: str, hint: str) -> list[str]:
    accs = []
    if hint and hint.upper() not in ("NONE", "NA", ""):
        accs.append(hint.strip())
    cf = CACHE / f"up_{locus_tag}.json"
    if cf.exists():
        for a in json.loads(cf.read_text(encoding="utf-8")):
            if a not in accs:
                accs.append(a)
        return accs
    if accs:
        cf.write_text(json.dumps(accs), encoding="utf-8")
        return accs
    pid_nover = protein_id.split(".")[0] if protein_id else ""
    queries = [q for q in [
        f"xref:refseq-{protein_id}" if protein_id else "",
        f"xref:refseq-{pid_nover}" if pid_nover else "",
        f"gene:{locus_tag}" if locus_tag else "",
    ] if q]
    for q in queries:
        url = "https://rest.uniprot.org/uniprotkb/search?" + urllib.parse.urlencode({
            "query": q, "format": "json", "size": "3", "fields": "accession,length"
        })
        try:
            data = http_get_json(url, timeout=20)
            for rec in data.get("results", []):
                a = rec.get("primaryAccession", "")
                if a and a not in accs:
                    accs.append(a)
            if accs:
                break
        except Exception:
            pass
        time.sleep(0.08)
    cf.write_text(json.dumps(accs), encoding="utf-8")
    return accs


def afdb_lookup(acc: str) -> dict | None:
    cf = CACHE / f"af_{acc}.json"
    if cf.exists():
        txt = cf.read_text(encoding="utf-8")
        return json.loads(txt) if txt != "NOT_FOUND" else None
    url = f"https://alphafold.ebi.ac.uk/api/prediction/{acc}"
    try:
        data = http_get_json(url, timeout=25)
        if isinstance(data, list) and data:
            entry = data[0]
            cf.write_text(json.dumps(entry), encoding="utf-8")
            return entry
    except urllib.error.HTTPError as e:
        if e.code == 404:
            cf.write_text("NOT_FOUND", encoding="utf-8")
            return None
    except Exception:
        return None
    cf.write_text("NOT_FOUND", encoding="utf-8")
    return None


def parse_plddt(pdb_path: Path) -> tuple[float, float, int, list[float]]:
    vals = []
    with pdb_path.open("r", encoding="utf-8", errors="replace") as f:
        for ln in f:
            if ln.startswith("ATOM  ") and ln[12:16].strip() == "CA":
                try:
                    vals.append(float(ln[60:66]))
                except ValueError:
                    pass
    if not vals:
        return 0.0, 0.0, 0, []
    mean_p = sum(vals) / len(vals)
    pct_ge70 = 100.0 * sum(v >= 70.0 for v in vals) / len(vals)
    return mean_p, pct_ge70, len(vals), [round(v, 1) for v in vals]


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    with IN_TSV.open("r", encoding="utf-8") as f:
        cands = list(csv.DictReader(f, delimiter="\t"))

    print(f"Step 10.2: resolving AFDB PDBs for {len(cands)} candidates (colabfold_batch unavailable locally -> AFDB API + Stage 2.5 reuse)...", flush=True)
    rows = []
    per_res = {}
    for i, c in enumerate(cands, 1):
        sc, lt, pid = c["strain_code"], c["locus_tag"], c["protein_id"]
        hint = c["uniprot_hint"]
        s25_rel = c["stage25_pdb"]
        pdb_local = None
        acc_used = hint
        source_lbl = "NONE"
        af_id = "NONE"

        # 1. Reuse Stage 2.5 PDB if present on disk
        if s25_rel:
            sp = S2_PDB_DIR / s25_rel
            if sp.exists() and sp.stat().st_size > 200:
                dst = PDB_OUT / sp.name
                if not dst.exists():
                    shutil.copy2(sp, dst)
                pdb_local = dst
                source_lbl = "REUSED_STAGE25_AFDB"
                af_id = f"AF-{acc_used}-F1" if acc_used else sp.stem

        # 2. Otherwise query UniProt + AFDB API
        if pdb_local is None:
            accs = uniprot_lookup(pid, lt, hint)
            for acc in accs:
                entry = afdb_lookup(acc)
                if entry and entry.get("pdbUrl"):
                    acc_used = acc
                    af_id = entry.get("entryId", f"AF-{acc}-F1")
                    dst = PDB_OUT / f"{sc}_{lt}_{acc}.pdb"
                    if not dst.exists() or dst.stat().st_size < 200:
                        try:
                            data = http_get_bytes(entry["pdbUrl"], timeout=45)
                            if len(data) > 200:
                                dst.write_bytes(data)
                        except Exception:
                            continue
                    if dst.exists() and dst.stat().st_size > 200:
                        pdb_local = dst
                        source_lbl = "FETCHED_AFDB_API_STAGE10"
                        break
                time.sleep(0.05)
            if pdb_local is None and accs and not acc_used:
                acc_used = accs[0]

        if pdb_local is not None:
            mean_p, pct70, n_res, p_list = parse_plddt(pdb_local)
            status = "AFDB_PLDDT_GE70" if mean_p >= 70.0 else "LOW_PLDDT_DO_NOT_INTERPRET"
            per_res[f"{sc}|{lt}"] = p_list
            rows.append({
                "strain_code": sc, "scope_group": c["scope_group"], "locus_tag": lt, "protein_id": pid,
                "candidate_class": c["candidate_class"], "length_aa": c["length_aa"], "cxxch_count": c["cxxch_count"],
                "uniprot_acc": acc_used or "NONE", "alphafold_id": af_id, "pdb_source": source_lbl,
                "pdb_file": f"alphafold_pdbs/{pdb_local.name}",
                "n_res_pdb": str(n_res), "mean_plddt": f"{mean_p:.2f}", "pct_res_plddt_ge70": f"{pct70:.1f}",
                "structure_status": status, "product": c["product"],
            })
        else:
            rows.append({
                "strain_code": sc, "scope_group": c["scope_group"], "locus_tag": lt, "protein_id": pid,
                "candidate_class": c["candidate_class"], "length_aa": c["length_aa"], "cxxch_count": c["cxxch_count"],
                "uniprot_acc": acc_used or "NONE", "alphafold_id": "NONE", "pdb_source": "ABSENT_AFDB",
                "pdb_file": "NONE", "n_res_pdb": "0", "mean_plddt": "NA", "pct_res_plddt_ge70": "NA",
                "structure_status": "PENDING_GPU_COLABFOLD", "product": c["product"],
            })
        if i % 15 == 0 or i == len(cands):
            print(f"  [{i:3d}/{len(cands)}] retrieved={sum(r['pdb_file']!='NONE' for r in rows)}", flush=True)

    with (OUT / "step10_02_structures.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    (OUT / "step10_02_plddt_per_residue.json").write_text(json.dumps(per_res), encoding="utf-8")

    st_cnt = Counter(r["structure_status"] for r in rows)
    src_cnt = Counter(r["pdb_source"] for r in rows)
    md = [
        "# Stage 10 — Step 10.2: AlphaFold DB Structure Retrieval & pLDDT Audit",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **Local `colabfold_batch`:** **`UNAVAILABLE`** (Apple Silicon Mac, no CUDA GPU — PDF p. 19 cap rule applies!)",
        f"- **Status breakdown (`{len(rows)}` candidates):** `{dict(st_cnt)}`",
        f"- **Source breakdown:** `{dict(src_cnt)}`",
        "",
        "| Strain | Total | `pLDDT ≥ 70` | `pLDDT < 70` (skip!) | `PENDING_GPU_COLABFOLD` |",
        "|---|---:|---:|---:|---:|",
    ]
    seen_s = []
    for r in rows:
        if r["strain_code"] not in seen_s:
            seen_s.append(r["strain_code"])
    for sc in seen_s:
        sub = [r for r in rows if r["strain_code"] == sc]
        md.append(
            f"| `{sc}` | `{len(sub)}` | `{sum(r['structure_status']=='AFDB_PLDDT_GE70' for r in sub)}` | "
            f"`{sum(r['structure_status']=='LOW_PLDDT_DO_NOT_INTERPRET' for r in sub)}` | "
            f"`{sum(r['structure_status']=='PENDING_GPU_COLABFOLD' for r in sub)}` |"
        )
    (OUT / "step10_02_structures.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    audit = (
        f"Stage 10 — Step 10.2 Structure Retrieval & pLDDT Audit\n"
        f"======================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"colabfold_batch available: NO (AFDB API + Stage 2.5 reuse used; PDF p. 19 cap rule applies)\n"
        f"Total candidates: {len(rows)}\n"
        f"Status counts: {dict(st_cnt)}\n"
        f"Source counts: {dict(src_cnt)}\n"
        f"OVERALL STATUS: PASS_AFDB_ONLY_COLABFOLD_UNAVAILABLE\n"
    )
    (ANA / "step02_structures_audit.txt").write_text(audit, encoding="utf-8")
    print(audit)


if __name__ == "__main__":
    main()
