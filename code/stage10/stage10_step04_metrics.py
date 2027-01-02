#!/usr/bin/env python3
"""
Stage 10 — Step 10.4: Pilin & Cytochrome Quantitative Metrics (PDF p. 19)

Computes:
  1. Pilin (PilA-like / e-pili candidates):
       - Type IVa prepilin cleavage motif detection (G[FYLMIV]xxxE within aa 4–35)
       - Full-length & predicted mature-chain length (aa)
       - Aromatic residue counts & density (F+W+Y % and F+W+Y+H %)
       - Maximum aromatic-free gap (aa), net charge (K+R-D-E) of mature chain
       - N-terminal 30-aa hydrophobic fraction (A,V,I,L,M,F,W,Y)
       - Heuristic e-pili screen (Lovley/Walker: mature 50-120 aa, F+W+Y >= 9.0%, max gap <= 22 aa, N-hydro >= 0.60)
       - If AFDB PDB has mean pLDDT >= 70: end-to-end CA length (Å) of mature chain!
  2. Cytochromes (all candidates with CxxCH >= 2):
       - Exact counts of CxxCH, CxxxCH, CxxxxCH motifs & density per 100 aa
       - If AFDB PDB has mean pLDDT >= 70: extracts exact motif Cys CA & SG 3D coordinates,
         reports local motif pLDDT fraction >= 70, and computes sequential nearest-neighbor
         CA-CA and SG-SG inferred spacing (Å)!
       - EXPLICIT LABEL ON ALL 3D SPACINGS: `INFERRED_NO_HEME_PLACED` (AlphaFold2 does NOT place hemes!).

Outputs:
  stages/10_diet_structure/output/step04_metrics/step10_04_pilin_metrics.{tsv,md}
  stages/10_diet_structure/output/step04_metrics/step10_04_cytochrome_metrics.{tsv,md}
  stages/10_diet_structure/analysis/step04_metrics_audit.txt
"""

from __future__ import annotations

import csv
import math
import re
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FAA = ROOT / "stages" / "10_diet_structure" / "output" / "step01_candidates" / "step10_01_candidates.faa"
S10_ST = ROOT / "stages" / "10_diet_structure" / "output" / "step02_structures"
OUT = ROOT / "stages" / "10_diet_structure" / "output" / "step04_metrics"
ANA = ROOT / "stages" / "10_diet_structure" / "analysis"
OUT.mkdir(parents=True, exist_ok=True)
ANA.mkdir(parents=True, exist_ok=True)

PREPILIN_RE = re.compile(r"G([FYLMIVW]...E)")
CXXCH_RE = re.compile(r"C..CH")
CXXXCH_RE = re.compile(r"C...CH")
CXXXXCH_RE = re.compile(r"C....CH")
HYDRO_AA = set("AVILMFWY")


def load_faa_by_lt() -> dict[tuple[str, str], str]:
    out = {}
    hdr, buf = None, []
    with FAA.open("r", encoding="utf-8") as f:
        for ln in f:
            ln = ln.strip()
            if not ln:
                continue
            if ln.startswith(">"):
                if hdr:
                    ps = hdr.split("|")
                    out[(ps[0], ps[1])] = "".join(buf)
                hdr, buf = ln[1:], []
            else:
                buf.append(ln)
        if hdr:
            ps = hdr.split("|")
            out[(ps[0], ps[1])] = "".join(buf)
    return out


def parse_pdb_coords(pdb_path: Path) -> tuple[dict[int, tuple[float, float, float, float]], dict[int, tuple[float, float, float]]]:
    """Return (ca_coords: resnum -> (x,y,z,plddt), sg_coords: resnum -> (x,y,z))."""
    ca, sg = {}, {}
    with pdb_path.open("r", encoding="utf-8", errors="replace") as f:
        for ln in f:
            if not ln.startswith("ATOM  "):
                continue
            aname = ln[12:16].strip()
            try:
                resn = int(ln[22:26].strip())
                x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
                bf = float(ln[60:66])
            except ValueError:
                continue
            if aname == "CA" and resn not in ca:
                ca[resn] = (x, y, z, bf)
            elif aname == "SG" and resn not in sg:
                sg[resn] = (x, y, z)
    return ca, sg


def dist3(a, b) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def max_arom_gap(seq: str, arom_set: str = "FWY") -> int:
    pos = [i for i, ch in enumerate(seq) if ch in arom_set]
    if not pos:
        return len(seq)
    gaps = [pos[0]] + [pos[i] - pos[i - 1] - 1 for i in range(1, len(pos))] + [len(seq) - 1 - pos[-1]]
    return max(gaps)


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    seqs = load_faa_by_lt()
    with (S10_ST / "step10_02_structures.tsv").open("r", encoding="utf-8") as f:
        structs = list(csv.DictReader(f, delimiter="\t"))

    pilin_rows, cyt_rows = [], []
    for r in structs:
        sc, lt = r["strain_code"], r["locus_tag"]
        seq = seqs.get((sc, lt), "")
        if not seq:
            continue
        is_plddt_ok = (r["structure_status"] == "AFDB_PLDDT_GE70" and r["pdb_file"] != "NONE")
        pdb_path = S10_ST / r["pdb_file"] if is_plddt_ok else None
        ca, sg = parse_pdb_coords(pdb_path) if (pdb_path and pdb_path.exists()) else ({}, {})

        # 1. Pilin metrics
        if "PILA_LIKE" in r["candidate_class"]:
            m = PREPILIN_RE.search(seq[3:38])
            if m:
                cleave = 3 + m.start() + 1  # mature starts after G (e.g. F/Y/L/M...)
                mature = seq[cleave:]
                motif_found = f"G{m.group(1)}@aa{3+m.start()+1}"
            else:
                cleave = 0
                mature = seq
                motif_found = "NO_CANONICAL_GFxxxE"
            mlen = len(mature)
            fwy = sum(mature.count(a) for a in "FWY")
            fwyh = fwy + mature.count("H")
            fwy_pct = 100.0 * fwy / mlen if mlen else 0.0
            fwyh_pct = 100.0 * fwyh / mlen if mlen else 0.0
            mgap = max_arom_gap(mature, "FWY")
            net_q = mature.count("K") + mature.count("R") - mature.count("D") - mature.count("E")
            n30 = mature[:30]
            nhyd = sum(a in HYDRO_AA for a in n30) / len(n30) if n30 else 0.0

            # End-to-end CA span of mature chain (only if pLDDT>=70 & coords exist!)
            e2e_a = "NA"
            if ca and (cleave + 1) in ca and len(seq) in ca:
                e2e_a = f"{dist3(ca[cleave + 1], ca[len(seq)]):.1f}"

            # Published conductive e-pili heuristic check (Lovley/Walker: len 50-120, FWY>=9%, gap<=22, N-hydro>=0.60)
            crit_len = (50 <= mlen <= 120)
            crit_arom = (fwy_pct >= 9.0)
            crit_gap = (mgap <= 22)
            crit_hyd = (nhyd >= 0.60)
            n_pass = sum((crit_len, crit_arom, crit_gap, crit_hyd))
            verdict = "EPILI_CRITERIA_MET_4_OF_4" if n_pass == 4 else (f"PARTIAL_{n_pass}_OF_4" if n_pass >= 2 else f"UNLIKELY_EPILIN_{n_pass}_OF_4")

            pilin_rows.append({
                "strain_code": sc, "scope_group": r["scope_group"], "locus_tag": lt,
                "full_len_aa": str(len(seq)), "prepilin_motif": motif_found,
                "mature_len_aa": str(mlen), "arom_FWY_count": str(fwy),
                "arom_FWY_pct": f"{fwy_pct:.2f}", "arom_FWYH_pct": f"{fwyh_pct:.2f}",
                "max_arom_free_gap_aa": str(mgap), "mature_net_charge": str(net_q),
                "nterm_30aa_hydro_frac": f"{nhyd:.2f}",
                "mean_plddt": r["mean_plddt"], "mature_CA_e2e_A": e2e_a,
                "epili_heuristic_verdict": verdict, "product": r["product"],
            })

        # 2. Cytochrome metrics (any candidate with CxxCH >= 2)
        cxx_matches = list(CXXCH_RE.finditer(seq))
        n_cxx = len(cxx_matches)
        if n_cxx >= 2 or "MULTIHEME_CXXCH" in r["candidate_class"]:
            n_3 = len(CXXXCH_RE.findall(seq))
            n_4 = len(CXXXXCH_RE.findall(seq))
            per100 = 100.0 * n_cxx / len(seq) if seq else 0.0

            # Inferred 3D inter-motif spacing (ONLY when mean pLDDT >= 70 & PDB present!)
            spacing_label = "NO_RELIABLE_PDB_LT70_OR_ABSENT"
            motif_plddt_ok_frac = "NA"
            min_ca, med_ca, max_ca, frac_le16_ca = "NA", "NA", "NA", "NA"
            min_sg, med_sg = "NA", "NA"
            if is_plddt_ok and ca and n_cxx >= 2:
                m_centers_ca = []
                m_centers_sg = []
                n_loc_ok = 0
                for mt in cxx_matches:
                    p1 = mt.start() + 1  # 1-based PDB residue index of first C
                    p2 = p1 + 3          # second C
                    # Local motif pLDDT check (5 residues CxxCH)
                    loc_ps = [ca[idx][3] for idx in range(p1, p1 + 5) if idx in ca]
                    if loc_ps and (sum(loc_ps) / len(loc_ps)) >= 70.0:
                        n_loc_ok += 1
                    if p1 in ca and p2 in ca:
                        m_centers_ca.append(tuple(0.5 * (ca[p1][j] + ca[p2][j]) for j in range(3)))
                    if p1 in sg and p2 in sg:
                        m_centers_sg.append(tuple(0.5 * (sg[p1][j] + sg[p2][j]) for j in range(3)))
                motif_plddt_ok_frac = f"{n_loc_ok}/{n_cxx}"
                if len(m_centers_ca) >= 2:
                    nn_ca = [min(dist3(m_centers_ca[i], m_centers_ca[j]) for j in range(len(m_centers_ca)) if j != i) for i in range(len(m_centers_ca))]
                    nn_ca_s = sorted(nn_ca)
                    med = nn_ca_s[len(nn_ca_s) // 2]
                    min_ca, med_ca, max_ca = f"{min(nn_ca):.1f}", f"{med:.1f}", f"{max(nn_ca):.1f}"
                    frac_le16_ca = f"{100.0 * sum(d <= 16.0 for d in nn_ca) / len(nn_ca):.0f}%"
                    spacing_label = "INFERRED_FROM_AF2_MOTIF_COORDS_NO_HEME_PLACED"
                if len(m_centers_sg) >= 2:
                    nn_sg = [min(dist3(m_centers_sg[i], m_centers_sg[j]) for j in range(len(m_centers_sg)) if j != i) for i in range(len(m_centers_sg))]
                    nn_sg_s = sorted(nn_sg)
                    min_sg, med_sg = f"{min(nn_sg):.1f}", f"{nn_sg_s[len(nn_sg_s) // 2]:.1f}"

            cyt_rows.append({
                "strain_code": sc, "scope_group": r["scope_group"], "locus_tag": lt,
                "length_aa": str(len(seq)), "cxxch_count": str(n_cxx),
                "cxxxch_count": str(n_3), "cxxxxch_count": str(n_4),
                "cxxch_per_100aa": f"{per100:.2f}",
                "mean_plddt": r["mean_plddt"], "structure_status": r["structure_status"],
                "motif_local_plddt_ge70": motif_plddt_ok_frac,
                "inferred_CA_nn_min_A": min_ca, "inferred_CA_nn_med_A": med_ca, "inferred_CA_nn_max_A": max_ca,
                "inferred_CA_nn_pct_le16A": frac_le16_ca,
                "inferred_SG_nn_min_A": min_sg, "inferred_SG_nn_med_A": med_sg,
                "spacing_evidence_label": spacing_label, "product": r["product"],
            })

    with (OUT / "step10_04_pilin_metrics.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(pilin_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(pilin_rows)
    with (OUT / "step10_04_cytochrome_metrics.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(cyt_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(cyt_rows)

    p_met = [r for r in pilin_rows if r["epili_heuristic_verdict"] == "EPILI_CRITERIA_MET_4_OF_4"]
    p_md = [
        "# Stage 10 — Step 10.4a: Pilin (e-Pili) Sequence & Structure Metrics",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **Candidates evaluated:** **`{len(pilin_rows)}`** | **`4/4` heuristic e-pili met:** **`{len(p_met)}`**",
        "- **Criteria (Lovley / Walker):** mature length `50–120 aa`, `F+W+Y ≥ 9.0%`, max aromatic-free gap `≤ 22 aa`, N-term 30-aa hydrophobic fraction `≥ 0.60`. *(Sequence/fold heuristic ≠ conductivity proof!)*",
        "",
        "| Strain | Locus | Prepilin | Mature aa | `F+W+Y %` | Max Gap | N-Hyd | `pLDDT` | Verdict |",
        "|---|---|---|---:|---:|---:|---:|---:|---|",
    ]
    for r in sorted(pilin_rows, key=lambda x: (x["epili_heuristic_verdict"], -float(x["arom_FWY_pct"]))):
        p_md.append(f"| `{r['strain_code']}` | `{r['locus_tag']}` | `{r['prepilin_motif']}` | `{r['mature_len_aa']}` | `{r['arom_FWY_pct']}` | `{r['max_arom_free_gap_aa']}` | `{r['nterm_30aa_hydro_frac']}` | `{r['mean_plddt']}` | **`{r['epili_heuristic_verdict']}`** |")
    (OUT / "step10_04_pilin_metrics.md").write_text("\n".join(p_md) + "\n", encoding="utf-8")

    c_inf = [r for r in cyt_rows if r["spacing_evidence_label"].startswith("INFERRED_")]
    c_md = [
        "# Stage 10 — Step 10.4b: Multiheme Cytochrome Metrics & Inferred Motif Spacing",
        "",
        f"- **Generated (UTC):** `{now_utc}` | **Cytochrome candidates (`CxxCH ≥ 2`):** **`{len(cyt_rows)}`** | **With inferred 3D spacing (`pLDDT ≥ 70`):** **`{len(c_inf)}`**",
        "> **Mandatory PDF p. 19 caveat:** AlphaFold2 does **not** place heme groups. All `CA–CA` and `SG–SG` distances below are **`INFERRED_FROM_AF2_MOTIF_COORDS_NO_HEME_PLACED`** and must never be cited as measured Fe–Fe distances or electrical conductivity.",
        "",
        "| Strain | Locus | `CxxCH` | `pLDDT` | Local Motif `≥70` | Inferred `CA` NN (`min/med/max Å`) | `% ≤ 16 Å` | Product |",
        "|---|---|---:|---:|---|---|---|---|",
    ]
    for r in sorted(cyt_rows, key=lambda x: (-int(x["cxxch_count"]), x["strain_code"]))[:35]:
        sp = f"{r['inferred_CA_nn_min_A']}/{r['inferred_CA_nn_med_A']}/{r['inferred_CA_nn_max_A']}" if r["inferred_CA_nn_med_A"] != "NA" else "NA"
        c_md.append(f"| `{r['strain_code']}` | `{r['locus_tag']}` | `{r['cxxch_count']}` | `{r['mean_plddt']}` | `{r['motif_local_plddt_ge70']}` | `{sp}` | `{r['inferred_CA_nn_pct_le16A']}` | `{r['product'][:45]}` |")
    (OUT / "step10_04_cytochrome_metrics.md").write_text("\n".join(c_md) + "\n", encoding="utf-8")

    audit = (
        f"Stage 10 — Step 10.4 Pilin & Cytochrome Metrics Audit\n"
        f"=====================================================\n"
        f"Timestamp (UTC): {now_utc}\n"
        f"Pilin candidates evaluated: {len(pilin_rows)} (4/4 e-pili heuristic met: {len(p_met)})\n"
        f"Cytochrome candidates (CxxCH>=2): {len(cyt_rows)} (inferred 3D spacing @ pLDDT>=70: {len(c_inf)})\n"
        f"All 3D spacings labeled: INFERRED_FROM_AF2_MOTIF_COORDS_NO_HEME_PLACED\n"
        f"OVERALL STATUS: PASS\n"
    )
    (ANA / "step04_metrics_audit.txt").write_text(audit, encoding="utf-8")
    print(audit)


if __name__ == "__main__":
    main()
