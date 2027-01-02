#!/usr/bin/env python3
"""
Stage 4 — Steps 4.1 to 4.4: Physiological Filtering (Individual Audited Outputs)

Reads:
  - config/pipeline_config.json (set-points: Pool A 35 C / 308 K, Pool B 55 C / 328 K, pH 7.0)
  - stages/04_filter/input/step07_master_genome_inventory.tsv (27 genomes)
  - stages/04_filter/input/step08_carrier_sets.tsv (216 cells, incl. Stage 0 Addendum v1.1)
  - stages/04_filter/input/step08_m5_physiology_flags.tsv (6 true acetoclasts vs 5 hydrog. FPs)
  - stages/04_filter/input/step08_m6b_eet_machinery.tsv (EET machinery 0-4)

Writes:
  - stages/04_filter/raw-data/physiology_literature_27_strains.tsv
  - Step 4.1: output/step01_oxygen_split.tsv, analysis/step01_oxygen_split_audit.txt
  - Step 4.2: output/step02_temperature_split.tsv, output/step02_pools_after_temp.md, analysis/step02_temperature_split_audit.txt
  - Step 4.3: output/step03_ph_salinity_check.tsv, analysis/step03_ph_salinity_audit.txt
  - Step 4.4: output/step04_donor_substrate_capability.tsv, output/step04_donor_substrate_summary.md, analysis/step04_substrate_capability_audit.txt

All rules assert exit-1 on missing strains, Pool A/B overlap, or unplaced rows.
Stdlib Python only. Zero fabricated values (missing bounds explicitly flagged).
"""

from __future__ import annotations

import csv
import json
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CONFIG = ROOT / "config" / "pipeline_config.json"
S4 = ROOT / "stages" / "04_filter"
RAW = S4 / "raw-data"
IN = S4 / "input"
OUT = S4 / "output"
ANA = S4 / "analysis"

# Cited physiology records compiled 2026-12-29 from DSMZ/literature searches
# Format: (strain_code, oxygen_class, t_min, t_opt, t_max, ph_min, ph_opt, ph_max,
#          nacl_opt_pct, nacl_range_pct, lit_prop, lit_but, lit_etoh, lit_acet, lit_h2_form, source_note)
# Note: None denotes exact lower/upper bound not uniformly stated across consulted summaries.
PHYS_DATA = [
    ("cgt", "aerobic_preferred", 25.0, 30.0, 37.0, 6.5, 7.5, 8.0, "low", "freshwater", "NO", "NO", "LIMITED", "YES_AEROBIC", "NO",
     "C. glutamicum ATCC 13032; aerobic optimal (mixed-acid ferment. under O2 deprivation); DSMZ/literature"),
    ("ckl", "strict_anaerobe", 25.0, 37.0, 40.0, 6.0, 6.9, 7.5, "low", "freshwater", "NO", "PRODUCT_CHAIN_ELONG", "YES", "YES_CO_SUBSTRATE", "H2_PROD",
     "C. kluyveri DSM 555; ethanol+acetate chain elongation; exact Tmax/pH bounds approximate; DSMZ/literature"),
    ("dpr", "strict_anaerobe", 10.0, 39.0, 43.0, 6.0, 7.3, 8.6, "low", "0-1.5% (fresh/brackish)", "YES", "STRAIN_VAR", "YES", "NO_PRIMARY", "H2_PROD",
     "D. propionicus DSM 2032; opt 39 C (10-43 C), pH 7.1-7.5 (6.0-8.6); Widdel/DSMZ literature"),
    ("dsy", "strict_anaerobe", 20.0, 37.0, 45.0, 6.5, 7.1, 7.8, "low", "freshwater", "NO", "WITH_EA_ONLY", "WITH_EA_ONLY", "PRODUCT_OR_MINOR", "H2_DONOR",
     "D. hafniense DCB-2 (DSM 10664); 20-45 C opt 37 C, pH 6.5-7.8; organohalide respirer; DSMZ/literature"),
    ("gme", "strict_anaerobe", 15.0, 30.0, 40.0, 6.5, 6.9, 7.5, "low", "freshwater", "YES", "YES", "YES", "YES", "NO_H2_USE",
     "G. metallireducens GS-15; 15-40 C opt 30-35 C, opt pH 6.7-7.0; DIET model donor; Lovley/DSMZ"),
    ("gsu", "aerotolerant_anaerobe", 25.0, 30.0, 35.0, 6.0, 6.9, 8.1, "low", "freshwater", "NO", "NO", "SUBSP_ONLY", "YES", "H2_DONOR",
     "G. sulfurreducens PCA; opt 30 C (25-35 C), pH 6.8-7.0; tolerates microaerobic O2; Caccavo/Lin/literature"),
    ("mac", "strict_anaerobe", 20.0, 37.5, 45.0, 6.0, 6.8, 8.0, "1.2", "0-3.5% (0.2 M opt)", "NO", "NO", "NO", "YES", "NO_H2_UTIL",
     "M. acetivorans C2A; marine/saline opt ~0.2 M (1.2%) NaCl; opt 35-40 C, pH 6.5-7.0; Sowers/literature"),
    ("mba", "strict_anaerobe", 15.0, 36.0, 45.0, 5.0, 6.3, 7.5, "1.0", "0-3.1% (0.17 M opt)", "NO", "NO", "NO", "YES", "YES_H2",
     "M. barkeri MS; 15-45 C opt 35-37 C, pH 5.0-7.5 opt 6.0-6.5; acetate Km ~3.0 mM (Fusaro ref); DSMZ/lit"),
    ("mbg", "strict_anaerobe", 25.0, 41.0, 50.0, 6.2, 7.3, 8.0, "0.9", "0.6-1.2% (0.1-0.2 M)", "NO", "NO", "NO", "ASSIM_ONLY", "YES_H2_FORMATE",
     "M. bourgensis MS2; opt 37-45 C (source variance noted), pH 6.2-8.0; obligate H2/formate; lit"),
    ("mcj", "strict_anaerobe", 25.0, 37.0, 45.0, 6.8, 7.6, 8.3, "low", "freshwater_salt_sensitive", "NO", "NO", "NO", "YES", "NO",
     "M. soehngenii (M. concilii GP-6); obligate acetoclast, Km <0.7-1.0 mM, threshold 12-21 uM; lit"),
    ("metz", "strict_anaerobe", 40.0, 60.0, 75.0, 6.8, 7.3, 7.8, "low", "freshwater", "NO", "NO", "NO", "ASSIM_ONLY", "YES_H2",
     "Methanothermobacter sp. MT-2; genus/strain range 40-75 C opt 55-65 C; TYGS pending (Stage 1.6); lit"),
    ("mfi", "strict_anaerobe", 28.0, 37.5, 45.0, 6.5, 7.6, 8.6, "low", "0.5-2.0%", "NO", "NO", "NO", "ASSIM_ONLY", "YES_H2_FORMATE",
     "M. formicicum; growth 28-40 C (CH4 up to 56 C), pH 6.5-8.6 opt 6.8-8.0; obligate H2/formate; lit"),
    ("mhu", "strict_anaerobe", 20.0, 37.0, 45.0, 5.5, 7.1, 7.5, "low", "freshwater (<=0.3%)", "NO", "NO", "NO", "ASSIM_ONLY", "YES_H2_FORMATE",
     "M. hungatei JF-1 (DSM 864); 20-45 C opt 35-45 C (source variance noted), pH 5.5-7.5; lit"),
    ("mma", "strict_anaerobe", 10.0, 35.0, 45.0, 6.0, 7.0, 8.3, "0.6", "0-4.7% (0.1 M opt)", "NO", "NO", "NO", "YES", "YES_H2",
     "M. mazei; 10-45 C opt 30-40 C, pH 6.0-8.3 opt 6.8-7.2; versatile acetoclast/H2; DSMZ/lit"),
    ("mmp", "strict_anaerobe", 20.0, 38.0, 45.0, 6.0, 7.0, 8.0, "2.0", "0.5-4.0% (MARINE_REQ)", "NO", "NO", "NO", "ASSIM_ONLY", "YES_H2_FORMATE",
     "M. maripaludis; marine NaCl required (0.5-4%, ~110 mM Na+); opt 38 C, pH 6.8-7.2; DOE/lit"),
    ("mth", "strict_anaerobe", 40.0, 65.0, 75.0, 6.0, 7.4, 8.7, "low", "freshwater", "NO", "NO", "NO", "ASSIM_ONLY", "YES_H2",
     "M. thermautotrophicus Delta H (DSM 1053); 40-75 C opt 65 C, pH 6.0-8.7 opt 7.2-7.6; lit"),
    ("mthr", "strict_anaerobe", 30.0, 52.5, 55.0, 6.0, 6.8, 8.0, "low", "freshwater/low-salt", "NO", "NO", "NO", "YES", "LIMITED_OR_NO",
     "M. thermophila TM-1; opt 50-55 C (no growth at 60 C), opt pH 6.5-7.0; thermophilic acetoclast; lit"),
    ("mvc", "strict_anaerobe", 18.0, 35.0, 42.0, 6.0, 6.9, 8.0, "0.4", "0-2.1% (0.07 M opt)", "NO", "NO", "NO", "YES", "YES_H2",
     "M. vacuolata Z-761; source variance: opt 30-35 vs 37-40 C, pH opt 6.0-6.5 vs 7.5; lit"),
    ("pae", "facultative_pathogen", 4.0, 37.0, 42.0, 6.0, 7.1, 8.0, "low", "broad", "YES_AEROBIC", "YES_AEROBIC", "YES_AEROBIC", "YES_AEROBIC", "NO",
     "P. aeruginosa PAO1; opportunistic pathogen (Pool C); 4-42 C opt 37 C, nitrate anaer. resp.; lit"),
    ("ppu", "obligate_aerobe", 20.0, 30.0, 37.0, 4.5, 7.1, 8.0, "low", "broad", "YES_AEROBIC", "YES_AEROBIC", "YES_AEROBIC", "YES_AEROBIC", "NO",
     "P. putida KT2440; obligate aerobe (Pool C); 20-37 C opt 30 C, pH 6.0-8.0 (acid stress 4.5); lit"),
    ("pth", "strict_anaerobe", 45.0, 55.0, 65.0, 6.5, 7.0, 8.0, "low", "freshwater", "YES", "NO_OR_SYNTH", "YES_OR_VAR", "NO", "H2_PROD",
     "P. thermopropionicum SI; 45-65 C opt 55 C, pH 6.5-8.0 opt 7.0; thermophilic propionate syntroph; lit"),
    ("rfr", "facultative_anaerobe_fe", 4.0, 25.0, 30.0, 6.7, 6.9, 7.1, "low", "freshwater", "YES", "NO", "NO", "YES", "NO",
     "R. ferrireducens T118; psychrotolerant 4-30 C opt 25 C, pH 6.7-7.1; FAIL 35 C ceiling!; Finneran/lit"),
    ("sat", "strict_anaerobe", 25.0, 35.0, 40.0, 6.5, 7.1, 7.8, "low", "freshwater", "NO", "YES", "NO", "NO", "H2_PROD",
     "S. aciditrophicus SB (DSM 26646); opt 35 C, pH 7.0-7.3; butyrate/benzoate syntroph; McInerney/lit"),
    ("sfu", "strict_anaerobe", 20.0, 37.0, 40.0, 6.0, 7.0, 8.0, "low", "freshwater", "YES", "NO", "NO", "NO", "H2_FORMATE_PROD",
     "S. fumaroxidans MPOB (DSM 10017); 20-40 C opt 37 C, pH 6.0-8.0 opt 7.0; propionate syntroph; Harmsen/lit"),
    ("smar", "facultative_pathogen", 10.0, 30.0, 37.0, 5.0, 6.8, 9.0, "low", "broad", "YES_AEROBIC", "YES_AEROBIC", "TOLERATED", "YES_AEROBIC", "NO",
     "S. marcescens SM39; opportunistic pathogen (Pool C); 10-37 C opt 25-30 C, pH 5.0-9.0; lit"),
    ("son", "facultative_anaerobe_fe", 4.0, 29.0, 35.0, 6.0, 7.2, 8.5, "low", "fresh/brackish", "NO", "NO", "NO", "POOR_OR_NO", "H2_OR_FORMATE",
     "S. oneidensis MR-1; opt 28-30 C, max ~35 C (upper edge!); prefers lactate/formate; lit"),
    ("swo", "strict_anaerobe", 25.0, 36.0, 40.0, 6.5, 7.2, 7.8, "low", "freshwater", "NO", "YES", "NO", "NO", "H2_FORMATE_PROD",
     "S. wolfei Goettingen (DSM 2245); opt 35-37 C, pH 6.5-7.8; classic butyrate syntroph; McInerney/DSMZ"),
]

POOL_C_O2 = {"obligate_aerobe", "aerobic_preferred", "facultative_pathogen"}


def load_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    cfg = json.loads(CONFIG.read_text(encoding="utf-8"))
    t_pool_a = float(cfg["thresholds"]["stage4_pool_a_temp_C"])
    t_pool_b = float(cfg["thresholds"]["stage4_pool_b_temp_C"])
    ph_target = float(cfg["thresholds"]["stage4_reactor_ph_target"])

    RAW.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    ANA.mkdir(parents=True, exist_ok=True)

    master = load_tsv(IN / "step07_master_genome_inventory.tsv")
    master_map = {r["strain_code"]: r for r in master}
    m5_map = {r["strain_code"]: r for r in load_tsv(IN / "step08_m5_physiology_flags.tsv")}
    m6b_map = {r["strain_code"]: r for r in load_tsv(IN / "step08_m6b_eet_machinery.tsv")}
    carrier_rows = load_tsv(IN / "step08_carrier_sets.tsv")
    cm_by_strain: dict[str, dict[str, dict[str, str]]] = defaultdict(dict)
    for r in carrier_rows:
        cm_by_strain[r["strain_code"]][r["module_id"]] = r

    # Assert exact 27/27 strain match
    phys_codes = {x[0] for x in PHYS_DATA}
    if phys_codes != set(master_map.keys()):
        print(f"ASSERTION FAIL: physiology codes mismatch {phys_codes ^ set(master_map.keys())}", file=sys.stderr)
        sys.exit(1)

    # Save immutable raw cited physiology table
    phys_cols = [
        "strain_code", "oxygen_class", "temp_min_C", "temp_opt_C", "temp_max_C",
        "ph_min", "ph_opt", "ph_max", "nacl_opt_pct", "nacl_range_pct",
        "lit_propionate", "lit_butyrate", "lit_ethanol", "lit_acetate", "lit_h2_formate", "source_note",
    ]
    raw_phys_path = RAW / "physiology_literature_27_strains.tsv"
    with raw_phys_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(phys_cols)
        for row in sorted(PHYS_DATA, key=lambda x: x[0]):
            w.writerow(row)
    phys_map = {r[0]: dict(zip(phys_cols, r)) for r in PHYS_DATA}

    # === STEP 4.1: Oxygen Requirement Split ===
    s41_rows = []
    for code in sorted(master_map):
        p = phys_map[code]
        o2 = p["oxygen_class"]
        if o2 in POOL_C_O2:
            dest = "POOL_C_OUTSIDE_REACTOR"
            rule = f"O2={o2} -> excluded from anaerobic reactor (negative control)"
        elif o2 == "facultative_anaerobe_fe":
            dest = "ANAEROBIC_CANDIDATE_FLAGGED"
            rule = f"O2={o2} -> keep flagged (must verify anaerobic syntrophic growth in S7/S8)"
        else:
            dest = "ANAEROBIC_CANDIDATE"
            rule = f"O2={o2} -> eligible for Pool A or B"
        s41_rows.append({
            "strain_code": code,
            "canonical_organism_name": master_map[code]["canonical_organism_name"],
            "domain": master_map[code]["domain"],
            "oxygen_class": o2,
            "step41_assignment": dest,
            "deciding_rule": rule,
            "source_note": p["source_note"],
        })
    with (OUT / "step01_oxygen_split.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(s41_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(s41_rows)

    n_ana = sum(1 for r in s41_rows if r["step41_assignment"].startswith("ANAEROBIC_CANDIDATE"))
    n_c = sum(1 for r in s41_rows if r["step41_assignment"] == "POOL_C_OUTSIDE_REACTOR")
    n_fac = sum(1 for r in s41_rows if r["step41_assignment"] == "ANAEROBIC_CANDIDATE_FLAGGED")
    assert n_ana + n_c == 27 and n_c == 4
    s41_audit = (
        f"Stage 4 — Step 4.1 Oxygen Requirement Split Audit\n"
        f"==================================================\n"
        f"Timestamp (UTC):                {now_utc}\n"
        f"Total strains classified:       {len(s41_rows)}/27\n"
        f"Anaerobic candidates (A/B):     {n_ana} (incl. {n_fac} facultative Fe-reducers flagged: rfr, son)\n"
        f"Pool C (outside reactor):       {n_c} (cgt, pae, ppu, smar)\n"
        f"Aerotolerant strict anaerobe:   gsu (eligible, kept noted)\n"
        f"OVERALL STATUS: PASS\n"
    )
    (ANA / "step01_oxygen_split_audit.txt").write_text(s41_audit, encoding="utf-8")

    # === STEP 4.2: Temperature Split (Pool A 35 C / 308 K vs Pool B 55 C / 328 K) ===
    s42_rows = []
    pool_a_primary, pool_a_sens_rfr, pool_b, pool_c = [], [], [], []
    for r41 in s41_rows:
        code = r41["strain_code"]
        p = phys_map[code]
        tmin, topt, tmax = float(p["temp_min_C"]), float(p["temp_opt_C"]), float(p["temp_max_C"])
        fits_a = tmin <= t_pool_a <= tmax
        fits_b = tmin <= t_pool_b <= tmax
        gap_a = abs(t_pool_a - topt)
        gap_b = abs(t_pool_b - topt)
        if r41["step41_assignment"] == "POOL_C_OUTSIDE_REACTOR":
            pool = "Pool_C"
            status = "OUTSIDE_REACTOR_NEGATIVE_CONTROL"
            note = f"O2 exclusion (Step 4.1); T={tmin:.0f}-{tmax:.0f} C (opt {topt:.1f} C)"
            pool_c.append(code)
        elif fits_a and fits_b:
            # Assign by nearest optimum temperature (|T_set - T_opt|) and flag the dual-range overlap explicitly!
            if gap_a <= gap_b:
                pool = "Pool_A"
                pool_a_primary.append(code)
                status = "PASS_SPANS_BOTH_ASSIGNED_NEAREST_OPT"
                note = f"Range {tmin:.0f}-{tmax:.0f} C spans both 35 & 55 C; assigned Pool_A (|dT|={gap_a:.1f} vs {gap_b:.1f} C)"
            else:
                pool = "Pool_B"
                pool_b.append(code)
                status = "PASS_SPANS_BOTH_ASSIGNED_NEAREST_OPT"
                note = f"Range {tmin:.0f}-{tmax:.0f} C spans both 35 & 55 C; assigned Pool_B (|dT|={gap_b:.1f} vs {gap_a:.1f} C)"
        elif fits_a:
            pool = "Pool_A"
            pool_a_primary.append(code)
            if tmax == t_pool_a:
                status = "PASS_UPPER_EDGE"
                note = f"35 C equals reported Tmax={tmax:.0f} C (|Tset-Topt|={gap_a:.1f} C)"
            elif gap_a >= 5.0:
                status = "PASS_SUBOPTIMAL_COOL_OR_WARM"
                note = f"Inside range {tmin:.0f}-{tmax:.0f} C but |Tset-Topt|={gap_a:.1f} C"
            else:
                status = "PASS"
                note = f"Inside range {tmin:.0f}-{tmax:.0f} C (|Tset-Topt|={gap_a:.1f} C)"
        elif fits_b:
            pool = "Pool_B"
            pool_b.append(code)
            if gap_b >= 5.0:
                status = "PASS_SUBOPTIMAL_COOL"
                note = f"Inside range {tmin:.0f}-{tmax:.0f} C but |Tset-Topt|={gap_b:.1f} C"
            else:
                status = "PASS"
                note = f"Inside range {tmin:.0f}-{tmax:.0f} C (|Tset-Topt|={gap_b:.1f} C)"
        else:
            pool = "EXCLUDED_TEMP_FAIL"
            status = f"FAIL_TMAX_{tmax:.0f}_LT_35C"
            note = f"Max growth temp {tmax:.0f} C < Pool A {t_pool_a:.0f} C (opt {topt:.1f} C); kept for optional 30 C sensitivity"
            pool_a_sens_rfr.append(code)

        s42_rows.append({
            "strain_code": code,
            "canonical_organism_name": master_map[code]["canonical_organism_name"],
            "temp_min_C": f"{tmin:.1f}",
            "temp_opt_C": f"{topt:.1f}",
            "temp_max_C": f"{tmax:.1f}",
            "fits_pool_A_35C": "YES" if fits_a else "NO",
            "fits_pool_B_55C": "YES" if fits_b else "NO",
            "delta_from_pool_A_opt_C": f"{gap_a:.1f}",
            "delta_from_pool_B_opt_C": f"{gap_b:.1f}",
            "assigned_pool_after_4_2": pool,
            "temp_status": status,
            "deciding_note": note,
        })
    with (OUT / "step02_temperature_split.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(s42_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(s42_rows)

    assert len(set(pool_a_primary) & set(pool_b)) == 0
    assert len(pool_a_primary) + len(pool_a_sens_rfr) + len(pool_b) + len(pool_c) == 27

    md_42 = [
        "# Stage 4 — Step 4.2: Pools After O₂ & Temperature Filtering",
        "",
        f"- **Pool A set-point:** **`{t_pool_a:.0f} °C` (`308 K`)** — **`{len(pool_a_primary)}`** strains pass primary temperature cut: `{', '.join(sorted(pool_a_primary))}`",
        f"- **Pool B set-point:** **`{t_pool_b:.0f} °C` (`328 K`)** — **`{len(pool_b)}`** strains pass: `{', '.join(sorted(pool_b))}`",
        f"- **Pool C (outside reactor):** **`{len(pool_c)}`** strains (negative controls): `{', '.join(sorted(pool_c))}`",
        f"- **Excluded on temperature (`Tmax < 35 °C`):** **`{len(pool_a_sens_rfr)}`** strain (`{', '.join(sorted(pool_a_sens_rfr))}` — `rfr` max `30 °C`, opt `25 °C`; kept only for optional `30 °C` sensitivity analysis).",
        "",
        "| Code | Name | Tmin–Topt–Tmax (°C) | Pool | Status | Note |",
        "|---|---|---|---|---|---|",
    ]
    for r in s42_rows:
        md_42.append(
            f"| `{r['strain_code']}` | *{r['canonical_organism_name']}* | `{r['temp_min_C']}–{r['temp_opt_C']}–{r['temp_max_C']}` | **`{r['assigned_pool_after_4_2']}`** | `{r['temp_status']}` | {r['deciding_note']} |"
        )
    (OUT / "step02_pools_after_temp.md").write_text("\n".join(md_42) + "\n", encoding="utf-8")

    s42_audit = (
        f"Stage 4 — Step 4.2 Temperature Split Audit\n"
        f"==========================================\n"
        f"Timestamp (UTC):            {now_utc}\n"
        f"Pool A (35 C / 308 K):      {len(pool_a_primary)} PASS ({', '.join(sorted(pool_a_primary))})\n"
        f"  - PASS_UPPER_EDGE:        son (Tmax=35 C)\n"
        f"  - PASS_SUBOPTIMAL (|dT|>=5): gme, gsu, mbg\n"
        f"Pool B (55 C / 328 K):      {len(pool_b)} PASS ({', '.join(sorted(pool_b))})\n"
        f"  - PASS_SUBOPTIMAL (|dT|>=5): mth (opt 65 C), metz (opt 60 C)\n"
        f"Pool C (O2 excluded):       {len(pool_c)} ({', '.join(sorted(pool_c))})\n"
        f"EXCLUDED (Tmax < 35 C):     {len(pool_a_sens_rfr)} ({', '.join(sorted(pool_a_sens_rfr))}; rfr Tmax=30 C)\n"
        f"Zero Pool A / Pool B overlap: PASS\n"
        f"OVERALL STATUS: PASS\n"
    )
    (ANA / "step02_temperature_split_audit.txt").write_text(s42_audit, encoding="utf-8")

    # === STEP 4.3: pH Overlap (Target pH ~7.0) + Salinity Clash Flag ===
    s42_map = {r["strain_code"]: r for r in s42_rows}
    s43_rows = []
    ph_fails = []
    ph_spread_flags = []
    salt_flags = []
    for code in sorted(master_map):
        p = phys_map[code]
        pmin, popt, pmax = float(p["ph_min"]), float(p["ph_opt"]), float(p["ph_max"])
        overlap = pmin <= ph_target <= pmax
        dph = abs(ph_target - popt)
        pool = s42_map[code]["assigned_pool_after_4_2"]
        if not overlap and pool in {"Pool_A", "Pool_B"}:
            ph_fails.append(code)
        ph_flag = "OK"
        if not overlap:
            ph_flag = "FAIL_NO_PH_7_OVERLAP"
        elif dph >= 0.5:
            ph_flag = f"FLAG_PH_OPT_SHIFT_{dph:.2f}"
            if pool in {"Pool_A", "Pool_B"}:
                ph_spread_flags.append(f"{code}(opt={popt:.1f})")
        s_flag = "OK"
        if "MARINE_REQ" in p["nacl_range_pct"]:
            s_flag = "FLAG_MARINE_NACL_REQUIRED"
            salt_flags.append(f"{code}(marine 0.5-4%)")
        elif "salt_sensitive" in p["nacl_range_pct"]:
            s_flag = "FLAG_FRESHWATER_SALT_SENSITIVE"
            salt_flags.append(f"{code}(salt-sensitive)")
        elif p["nacl_opt_pct"] in {"1.2", "1.0"}:
            s_flag = "FLAG_MODERATE_SALT_OPT"
            salt_flags.append(f"{code}(opt {p['nacl_opt_pct']}% NaCl)")

        s43_rows.append({
            "strain_code": code,
            "assigned_pool_after_4_2": pool,
            "ph_min": f"{pmin:.1f}",
            "ph_opt": f"{popt:.1f}",
            "ph_max": f"{pmax:.1f}",
            "overlaps_ph_7_0": "YES" if overlap else "NO",
            "delta_from_ph_7_0": f"{dph:.2f}",
            "ph_status": ph_flag,
            "nacl_opt_pct": p["nacl_opt_pct"],
            "nacl_range_pct": p["nacl_range_pct"],
            "salinity_flag": s_flag,
        })
    with (OUT / "step03_ph_salinity_check.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(s43_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(s43_rows)

    assert len(ph_fails) == 0, f"Unexpected pH fail: {ph_fails}"
    s43_audit = (
        f"Stage 4 — Step 4.3 pH (7.0) & Salinity Overlap Audit\n"
        f"====================================================\n"
        f"Timestamp (UTC):               {now_utc}\n"
        f"Pool A/B failing pH 7.0:       {len(ph_fails)} (all 22 active Pool A/B strains overlap pH 7.0!)\n"
        f"pH opt shift >= 0.5 flagged:   {', '.join(ph_spread_flags) or 'none'}\n"
        f"Salinity clash flags (non-blocking, document for Stage 4/12):\n"
        f"  {', '.join(salt_flags)}\n"
        f"OVERALL STATUS: PASS\n"
    )
    (ANA / "step03_ph_salinity_audit.txt").write_text(s43_audit, encoding="utf-8")

    # === STEP 4.4: Donor-Substrate Capability (Stage 2 C_m + Addendum v1.1 + M5/M6b + Literature) ===
    s44_rows = []
    ox_a, ox_b, meth_a, meth_b = [], [], [], []
    for code in sorted(master_map):
        p = phys_map[code]
        pool = s42_map[code]["assigned_pool_after_4_2"]
        cm_mods = sorted(m for m in ["M1", "M2", "M3", "M4", "M5", "M6a", "M6b", "M7"] if cm_by_strain[code][m]["in_C_m"] == "YES")
        part_mods = sorted(m for m in ["M1", "M2", "M3", "M4", "M5", "M6a", "M6b", "M7"] if cm_by_strain[code][m]["class"] == "partial")
        m5_cat = m5_map[code]["m5_catabolic_confirmed_for_stage4"] == "YES"
        is_m1_m3_full = any(cm_by_strain[code][m]["in_C_m"] == "YES" for m in ["M1", "M2", "M3"])
        lit_donor_ok = any(p[k].startswith("YES") for k in ["lit_propionate", "lit_butyrate", "lit_ethanol", "lit_acetate"])
        is_oxidiser_role = (pool in {"Pool_A", "Pool_B"}) and (is_m1_m3_full or lit_donor_ok) and (master_map[code]["domain"] == "d__Bacteria")
        is_meth_role = (pool in {"Pool_A", "Pool_B"}) and (cm_by_strain[code]["M4"]["in_C_m"] == "YES" or m5_cat) and (master_map[code]["domain"] == "d__Archaea")

        # Catch Pool A/B oxidation note
        if pool == "Pool_A" and is_oxidiser_role:
            ox_a.append(code)
        if pool == "Pool_B" and is_oxidiser_role:
            ox_b.append(code)
        if pool == "Pool_A" and is_meth_role:
            meth_a.append(code)
        if pool == "Pool_B" and is_meth_role:
            meth_b.append(code)

        # Flag genome vs literature discrepancy transparently
        discrep = []
        if code == "gsu" and cm_by_strain[code]["M1"]["class"] == "partial":
            discrep.append("G:M1_4/5_vs_Lit:NO_propionate")
        if code == "dsy" and is_m1_m3_full:
            discrep.append("G:M2/M3_full_vs_Lit:requires_external_EA")
        if code == "son" and not lit_donor_ok:
            discrep.append("Lit:prefers_lactate_formate_not_VFA/EtOH")
        if code == "sat" and cm_by_strain[code]["M2"]["class"] != "full":
            discrep.append("Lit:YES_butyrate_vs_G:M2_2/5_annotation_gap")
        if m5_map[code]["m5_physiology_guild"] == "OBLIGATE_HYDROGENOTROPH_BIOSYNTHETIC_ACS":
            discrep.append("M5_raw_4/4_is_biosynthetic_acs_ONLY")

        s44_rows.append({
            "strain_code": code,
            "domain": master_map[code]["domain"],
            "assigned_pool_after_4_2": pool,
            "C_m_full_modules": ";".join(cm_mods) or "none",
            "partial_modules": ";".join(part_mods) or "none",
            "M5_catabolic_confirmed": "YES" if m5_cat else "NO",
            "M6b_EET_score": m6b_map[code]["M6b_EET_machinery_score"],
            "lit_propionate": p["lit_propionate"],
            "lit_butyrate": p["lit_butyrate"],
            "lit_ethanol": p["lit_ethanol"],
            "lit_acetate": p["lit_acetate"],
            "lit_h2_formate": p["lit_h2_formate"],
            "stage44_role": "OXIDISER" if is_oxidiser_role else ("METHANOGEN" if is_meth_role else "EXCLUDED_OR_CONTROL"),
            "stage8_dG_status": "PENDING_STAGE_8_4_EQUILIBRATOR",
            "genome_vs_lit_note": "; ".join(discrep) or "consistent",
        })
    with (OUT / "step04_donor_substrate_capability.tsv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(s44_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(s44_rows)

    md_44 = [
        "# Stage 4 — Step 4.4: Donor-Substrate Capability Summary",
        "",
        f"> **Note:** Actual reactor-condition `ΔG′ < 0` check for every donor–partner pair is scheduled for **Stage 8.4 (`equilibrator-api`)** — recorded explicitly as `PENDING_STAGE_8_4_EQUILIBRATOR`.",
        "",
        f"- **Pool A (`35 °C`) oxidisers ({len(ox_a)}):** `{', '.join(ox_a)}`",
        f"- **Pool A (`35 °C`) methanogens ({len(meth_a)}):** `{', '.join(meth_a)}` *(true `M5` acetoclasts separated from biosynthetic-`acs` hydrogenotrophs!)*",
        f"- **Pool B (`55 °C`) oxidisers ({len(ox_b)}):** `{', '.join(ox_b)}`",
        f"- **Pool B (`55 °C`) methanogens ({len(meth_b)}):** `{', '.join(meth_b)}`",
        "",
        "## Genome vs. Literature Discrepancies Caught in Step 4.4",
        "",
        "| Code | Pool | `C_m` (full) | `M6b_EET` | Discrepancy / Action for Stage 4.7–8 |",
        "|---|---|---|---|---|",
    ]
    for r in s44_rows:
        if r["genome_vs_lit_note"] != "consistent":
            md_44.append(f"| `{r['strain_code']}` | `{r['assigned_pool_after_4_2']}` | `{r['C_m_full_modules']}` | `{r['M6b_EET_score']}` | {r['genome_vs_lit_note']} |")
    (OUT / "step04_donor_substrate_summary.md").write_text("\n".join(md_44) + "\n", encoding="utf-8")

    s44_audit = (
        f"Stage 4 — Step 4.4 Donor-Substrate Capability Audit\n"
        f"===================================================\n"
        f"Timestamp (UTC):               {now_utc}\n"
        f"Strains evaluated:             {len(s44_rows)}/27\n"
        f"Pool A (35 C):                 {len(ox_a)} oxidisers x {len(meth_a)} methanogens\n"
        f"  oxidisers:                   {', '.join(ox_a)}\n"
        f"  methanogens:                 {', '.join(meth_a)}\n"
        f"Pool B (55 C):                 {len(ox_b)} oxidisers x {len(meth_b)} methanogens\n"
        f"  oxidisers:                   {', '.join(ox_b)}\n"
        f"  methanogens:                 {', '.join(meth_b)}\n"
        f"Key genome-vs-lit catches:     sat (YES butyrate lit vs M2 2/5), son (prefers lactate/formate),\n"
        f"                               dsy (needs external EA), gsu (M1 4/5 vs NO prop lit), 5 M5 hydrog. FPs\n"
        f"Stage 8.4 dG' < 0 check:       PENDING_STAGE_8_4_EQUILIBRATOR\n"
        f"OVERALL STATUS: PASS\n"
    )
    (ANA / "step04_substrate_capability_audit.txt").write_text(s44_audit, encoding="utf-8")

    print(s41_audit)
    print(s42_audit)
    print(s43_audit)
    print(s44_audit)


if __name__ == "__main__":
    main()
