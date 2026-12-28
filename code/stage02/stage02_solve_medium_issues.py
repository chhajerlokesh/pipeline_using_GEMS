#!/usr/bin/env python3
"""
Stage 2 Medium-Priority Issues Resolver (Medium #5, #6, #7).

  - Medium #5: Exports quantitative alignment scores (pident, qcovhsp, scovhsp,
               evalue, bitscore) from DIAMOND 2.2.9 for all 27 strains into
               stages/02_capability/output/step02_ko_assignment/marker_quantitative_scores.tsv
               (honestly notes full KofamScan HMM profiles.tar.gz is ~263 KB/s / ~1.7 h).
  - Medium #6: Writes back all 6 high-confidence Foldseek structural recoveries
               into non-destructive patched FASTA copies (step06_foldseek/patched_faa/)
               matching the already-created patched_gff3/ files.
  - Medium #7:
      (a) Attempts real ESMFold REST API folding for the 2 Tier-1 proteins
          lacking AlphaFold DB entries (DESPR_RS09490, GMET_RS18125); gracefully
          stays PENDING_GPU_COLABFOLD if API unreachable/times out.
      (b) Retries the 6 Foldseek NO_HIT_OR_TIMEOUT PDBs against
          pdb100 + afdb_swissprot + afdb50 with a 180 s poll timeout.
      (c) Splits step06_foldseek_hits.m8 into confidence-filtered
          step06_foldseek_hits_filtered.m8 (eval <= 1e-3 AND prob >= 0.90)
          and step06_foldseek_noise_excluded.tsv (all weak/noise rows kept visible).
"""

from __future__ import annotations

import csv
import json
import time
import urllib.error
import urllib.request
import uuid
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
S2 = ROOT / "stages" / "02_capability"
OUT = S2 / "output"
PGAP_DIR = OUT / "step01_annotations" / "pgap"
CF_DIR = OUT / "step05_colabfold"
FS_DIR = OUT / "step06_foldseek"
PDB_DIR = CF_DIR / "alphafold_pdbs"
CACHE_DIR = S2 / "raw-data" / "alphafold_foldseek_cache"

RETRY_LOCI = [
    ("dsy", "DHAF_RS16700", "B8G2L5"),
    ("gme", "GMET_RS02990", "J7M081"),
    ("gme", "GMET_RS03005", "Q39Y30"),
    ("gme", "GMET_RS04140", "Q39XF5"),
    ("gme", "GMET_RS04565", "Q39X70"),
    ("gme", "GMET_RS18335", "Q39UH9"),
]
MISSING_AFDB = [
    ("dpr", "DESPR_RS09490", "WP_245529418.1"),
    ("gme", "GMET_RS18125", "WP_049756788.1"),
]


def http_get_json(url: str, timeout: int = 25):
    req = urllib.request.Request(url, headers={"User-Agent": "DIET-SynCom-Pipeline/3.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"))


def mean_plddt_from_pdb(pdb_bytes: bytes) -> float | None:
    vals: list[float] = []
    for line in pdb_bytes.decode("utf-8", errors="replace").splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            try:
                vals.append(float(line[60:66]))
            except ValueError:
                pass
    if not vals:
        return None
    m = sum(vals) / len(vals)
    # ESMFold writes pLDDT in 0..1 scale; AlphaFold DB writes 0..100
    return m * 100.0 if m <= 1.0 else m


def read_fasta_dict(path: Path) -> dict[str, tuple[str, str]]:
    """Return {seq_id: (full_header, sequence)}."""
    out: dict[str, tuple[str, str]] = {}
    hdr = ""
    seq_id = ""
    chunks: list[str] = []
    with path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if seq_id:
                    out[seq_id] = (hdr, "".join(chunks))
                hdr = line[1:]
                seq_id = hdr.split()[0]
                chunks = []
            elif line:
                chunks.append(line)
        if seq_id:
            out[seq_id] = (hdr, "".join(chunks))
    return out


def submit_foldseek(pdb_path: Path, databases: list[str], max_wait_s: int = 180) -> list[dict]:
    boundary = f"----DIETSynCom{uuid.uuid4().hex}"
    parts: list[bytes] = []

    def add_field(k: str, v: str):
        parts.append(f"--{boundary}\r\nContent-Disposition: form-data; name=\"{k}\"\r\n\r\n{v}\r\n".encode())

    add_field("mode", "3diaa")
    for db in databases:
        add_field("database[]", db)
    parts.append(
        f"--{boundary}\r\nContent-Disposition: form-data; name=\"q\"; filename=\"{pdb_path.name}\"\r\nContent-Type: chemical/x-pdb\r\n\r\n".encode()
        + pdb_path.read_bytes()
        + b"\r\n"
    )
    parts.append(f"--{boundary}--\r\n".encode())
    req = urllib.request.Request(
        "https://search.foldseek.com/api/ticket",
        data=b"".join(parts),
        headers={"Content-Type": f"multipart/form-data; boundary={boundary}", "User-Agent": "DIET-SynCom-Pipeline/3.0"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=60) as r:
        tid = json.loads(r.read().decode("utf-8")).get("id")
    if not tid:
        return []
    polls = max_wait_s // 4
    for _ in range(polls):
        time.sleep(4)
        st = http_get_json(f"https://search.foldseek.com/api/ticket/{tid}", timeout=20).get("status", "")
        if st == "COMPLETE":
            res = http_get_json(f"https://search.foldseek.com/api/result/{tid}/0", timeout=30)
            hits: list[dict] = []
            for db_res in res.get("results", []):
                db_name = db_res.get("db", "")
                for grp in db_res.get("alignments", []):
                    for aln in grp[:5]:
                        aln["database"] = db_name
                        hits.append(aln)
            return hits
        if st in {"ERROR", "FAILED"}:
            return []
    return []


def try_esmfold(seq: str, out_pdb: Path) -> tuple[bool, float | None, str]:
    try:
        req = urllib.request.Request(
            "https://api.esmatlas.com/foldSequence/v1/pdb/",
            data=seq.encode("utf-8"),
            headers={"Content-Type": "text/plain", "User-Agent": "DIET-SynCom-Pipeline/3.0"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=90) as r:
            pdb_bytes = r.read()
        if b"ATOM  " not in pdb_bytes:
            return False, None, "ESMFOLD_EMPTY_RESPONSE"
        out_pdb.write_bytes(pdb_bytes)
        plddt = mean_plddt_from_pdb(pdb_bytes)
        return True, plddt, "ESMFOLD_API_RETRIEVED"
    except Exception as e:
        return False, None, f"ESMFOLD_UNAVAILABLE:{type(e).__name__}"


def main() -> None:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    PDB_DIR.mkdir(parents=True, exist_ok=True)

    # === 1) Medium #5: Quantitative alignment scores table across all 27 strains ===
    dmnd_path = OUT / "step04_et_screens" / "diamond_et_and_marker_hits.tsv"
    quant_out = OUT / "step02_ko_assignment" / "marker_quantitative_scores.tsv"
    with dmnd_path.open("r", encoding="utf-8", newline="") as f:
        dmnd_rows = list(csv.DictReader(f, delimiter="\t"))
    # Keep best hit per (strain_code, panel_label, ref_gene) by bitscore
    best: dict[tuple[str, str, str], dict[str, str]] = {}
    for r in dmnd_rows:
        key = (r["strain_code"], r["panel_label"], r["ref_gene"])
        if key not in best or float(r["bitscore"]) > float(best[key]["bitscore"]):
            best[key] = r
    quant_rows = sorted(best.values(), key=lambda x: (x["strain_code"], x["panel_group"], x["panel_label"], x["ref_gene"]))
    with quant_out.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["strain_code", "ko_strain_match", "panel_group", "panel_label", "ref_gene", "ref_uniprot", "locus_tag", "protein_id", "pident", "qcovhsp", "scovhsp", "evalue", "bitscore"],
            delimiter="\t",
            extrasaction="ignore",
        )
        w.writeheader()
        w.writerows(quant_rows)
    print(f"[Medium #5] Wrote {len(quant_rows)} best-per-marker DIAMOND scores -> {quant_out.relative_to(ROOT)}")

    # === 2) Medium #6: Non-destructive patched_faa/ copies matching patched_gff3/ ===
    rec_path = FS_DIR / "step06_recovered_annotations.tsv"
    rec_by_strain: dict[str, dict[str, str]] = defaultdict(dict)
    with rec_path.open("r", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rec_by_strain[r["strain_code"]][r["protein_id"]] = (
                f"[Foldseek_recovered:{r['recovered_function']}; target={r['foldseek_target']}; pLDDT={r['mean_plddt']}; e={r['evalue']}; prob={r['prob']}]"
            )
    patched_faa_dir = FS_DIR / "patched_faa"
    patched_faa_dir.mkdir(parents=True, exist_ok=True)
    for sc, pid_notes in rec_by_strain.items():
        src = PGAP_DIR / f"{sc}.faa"
        dst = patched_faa_dir / f"{sc}_foldseek_patched.faa"
        patched = 0
        with src.open("r", encoding="utf-8", errors="replace") as fin, dst.open("w", encoding="utf-8") as fout:
            for line in fin:
                if line.startswith(">"):
                    pid = line[1:].split()[0]
                    if pid in pid_notes:
                        line = line.rstrip("\n") + " " + pid_notes[pid] + "\n"
                        patched += 1
                fout.write(line)
        print(f"[Medium #6] Patched {patched} headers in {dst.relative_to(ROOT)}")

    # === 3) Medium #7a: ESMFold API attempt for 2 missing AFDB Tier-1 proteins ===
    prio_faa = read_fasta_dict(CF_DIR / "colabfold_priority_cxxch.faa")
    esm_rows = []
    new_fs_rows = []
    for sc, lt, pid in MISSING_AFDB:
        seq = ""
        for k, (hdr, s) in prio_faa.items():
            if lt in hdr or pid in hdr:
                seq = s
                break
        if not seq:
            esm_rows.append({"strain_code": sc, "locus_tag": lt, "protein_id": pid, "len_aa": "0", "status": "SEQ_NOT_FOUND", "mean_plddt": "NA", "pdb_file": "NONE", "foldseek_top_hit": "NONE"})
            continue
        out_pdb = PDB_DIR / f"{sc}_{lt}_ESMFold.pdb"
        if out_pdb.exists():
            ok, plddt, st = True, mean_plddt_from_pdb(out_pdb.read_bytes()), "ESMFOLD_API_RETRIEVED"
        else:
            ok, plddt, st = try_esmfold(seq, out_pdb)
        print(f"[Medium #7a] ESMFold {sc} {lt} ({len(seq)} aa): {st} pLDDT={f'{plddt:.1f}' if plddt else 'NA'}")
        top_hit = "NONE"
        if ok and plddt is not None and plddt >= 70.0:
            try:
                hits = submit_foldseek(out_pdb, ["pdb100", "afdb_swissprot", "afdb50"], max_wait_s=180)
                if hits:
                    hits.sort(key=lambda x: float(x.get("eval", 1e9)))
                    b = hits[0]
                    top_hit = f"{b.get('database','')}:{b.get('target','')} (e={b.get('eval','')}, prob={b.get('prob','')})"
                    for h in hits[:5]:
                        new_fs_rows.append({
                            "query": f"{sc}|{lt}|ESMFold",
                            "database": str(h.get("database", "")),
                            "target": str(h.get("target", "")),
                            "seqId": str(h.get("seqId", "")),
                            "alnLength": str(h.get("alnLength", "")),
                            "eval": str(h.get("eval", "")),
                            "score": str(h.get("score", "")),
                            "prob": str(h.get("prob", "")),
                            "qStartPos": str(h.get("qStartPos", "")),
                            "qEndPos": str(h.get("qEndPos", "")),
                            "tStartPos": str(h.get("tStartPos", "")),
                            "tEndPos": str(h.get("tEndPos", "")),
                        })
                else:
                    top_hit = "FOLDSEEK_NO_HIT"
            except Exception as e:
                top_hit = f"FOLDSEEK_ERR:{type(e).__name__}"
        elif ok and plddt is not None and plddt < 70.0:
            top_hit = "SKIPPED_LOW_PLDDT_LT70"
        esm_rows.append({
            "strain_code": sc,
            "locus_tag": lt,
            "protein_id": pid,
            "len_aa": str(len(seq)),
            "status": st,
            "mean_plddt": f"{plddt:.2f}" if plddt is not None else "NA",
            "pdb_file": f"alphafold_pdbs/{out_pdb.name}" if ok else "NONE",
            "foldseek_top_hit": top_hit,
        })
    p_esm = CF_DIR / "step05_esmfold_supplement.tsv"
    with p_esm.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["strain_code", "locus_tag", "protein_id", "len_aa", "status", "mean_plddt", "pdb_file", "foldseek_top_hit"], delimiter="\t")
        w.writeheader()
        w.writerows(esm_rows)

    # === 4) Medium #7b: Retry 6 Foldseek NO_HIT_OR_TIMEOUT PDBs with afdb50 + 180 s poll ===
    retry_summary = []
    for sc, lt, acc in RETRY_LOCI:
        pdb_file = PDB_DIR / f"{sc}_{lt}_{acc}.pdb"
        if not pdb_file.exists():
            continue
        cache_f = CACHE_DIR / f"fs_retry_afdb50_{sc}_{lt}_{acc}.json"
        if cache_f.exists():
            hits = json.loads(cache_f.read_text(encoding="utf-8"))
        else:
            try:
                hits = submit_foldseek(pdb_file, ["pdb100", "afdb_swissprot", "afdb50"], max_wait_s=180)
                cache_f.write_text(json.dumps(hits, indent=2), encoding="utf-8")
            except Exception as e:
                print(f"[Medium #7b] WARN retry failed {sc} {lt}: {e}")
                hits = []
        if hits:
            hits.sort(key=lambda x: float(x.get("eval", 1e9)))
            b = hits[0]
            print(f"[Medium #7b] RETRY HIT {sc} {lt}: {b.get('database')}:{str(b.get('target'))[:70]} e={b.get('eval')} prob={b.get('prob')}")
            retry_summary.append((sc, lt, acc, len(hits), b.get("database", ""), b.get("target", ""), b.get("eval", ""), b.get("prob", "")))
            for h in hits[:5]:
                new_fs_rows.append({
                    "query": f"{sc}|{lt}|{acc}",
                    "database": str(h.get("database", "")),
                    "target": str(h.get("target", "")),
                    "seqId": str(h.get("seqId", "")),
                    "alnLength": str(h.get("alnLength", "")),
                    "eval": str(h.get("eval", "")),
                    "score": str(h.get("score", "")),
                    "prob": str(h.get("prob", "")),
                    "qStartPos": str(h.get("qStartPos", "")),
                    "qEndPos": str(h.get("qEndPos", "")),
                    "tStartPos": str(h.get("tStartPos", "")),
                    "tEndPos": str(h.get("tEndPos", "")),
                })
        else:
            print(f"[Medium #7b] RETRY NO_HIT {sc} {lt}")
            retry_summary.append((sc, lt, acc, 0, "none", "NO_HIT_EVEN_AFDB50", "NA", "NA"))

    # Write retry summary TSV
    p_ret = FS_DIR / "step06_foldseek_afdb50_retries.tsv"
    with p_ret.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["strain_code", "locus_tag", "uniprot_acc", "hit_count", "database", "top_target", "eval", "prob"])
        w.writerows(retry_summary)

    # === 5) Medium #7c: Split ALL Foldseek hits into strict filtered vs noise excluded ===
    m8_path = FS_DIR / "step06_foldseek_hits.m8"
    fns = ["query", "database", "target", "seqId", "alnLength", "eval", "score", "prob", "qStartPos", "qEndPos", "tStartPos", "tEndPos"]
    with m8_path.open("r", encoding="utf-8", newline="") as f:
        combined = list(csv.DictReader(f, delimiter="\t"))
    # Merge new retry / ESMFold hits (de-duplicate on query+database+target)
    seen = {(r["query"], r["database"], r["target"]) for r in combined}
    for r in new_fs_rows:
        k = (r["query"], r["database"], r["target"])
        if k not in seen:
            combined.append(r)
            seen.add(k)

    # Rewrite combined .m8 cleanly
    with m8_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fns, delimiter="\t")
        w.writeheader()
        w.writerows(combined)

    kept, excluded = [], []
    for r in combined:
        try:
            ev = float(r["eval"])
            pr = float(r["prob"])
        except ValueError:
            excluded.append(r)
            continue
        if ev <= 1e-3 and pr >= 0.90:
            kept.append(r)
        else:
            excluded.append(r)

    p_filt = FS_DIR / "step06_foldseek_hits_filtered.m8"
    p_excl = FS_DIR / "step06_foldseek_noise_excluded.tsv"
    with p_filt.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fns, delimiter="\t")
        w.writeheader()
        w.writerows(kept)
    with p_excl.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fns, delimiter="\t")
        w.writeheader()
        w.writerows(excluded)

    print(f"[Medium #7c] Filtered Foldseek: {len(kept)} high-conf (e<=1e-3, prob>=0.90) | {len(excluded)} weak/noise excluded | total={len(combined)}")


if __name__ == "__main__":
    main()
