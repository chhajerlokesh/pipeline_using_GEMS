#!/usr/bin/env python3
"""Stage 12 Step 12.3 — Remediated v2: Comprehensive Risk Register (19 structured risks).

Adds:
  - Clarified R-08 salinity (0/11 specified consortia pair mac + mcj together)
  - R-17 sfu borderline CheckM2 contamination (4.99% local vs <5.0%; GTDB 4.92%)
  - R-18 6 SAME_SPECIES_DIFF_STRAIN KEGG sibling mappings (separated from R-14!)
  - R-19 METH_METH acetate competition & 02154/01536 0.0003 CCI tie
  - Updated R-16 noting supplemental 02154/01955 Gate-2 addendum
"""
import csv
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "stages/12_spec/output/step03_risks"
AUDIT_PATH = ROOT / "stages/12_spec/analysis/step03_risk_register_audit.txt"


def read_tsv(path: Path):
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, fieldnames, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    AUDIT_PATH.parent.mkdir(parents=True, exist_ok=True)

    vfdb = {r["strain_code"]: r for r in read_tsv(ROOT / "stages/04_filter/output/step06_stage3_flags_status.tsv")}
    inv = {r["strain_code"]: r for r in read_tsv(ROOT / "stages/01_genomes/output/step07_master_genome_inventory.tsv")}
    s10 = {r["strain_code"]: r for r in read_tsv(ROOT / "stages/10_diet_structure/output/step05_competence/step10_05_diet_competence_calls.tsv")}
    s11_val = read_tsv(ROOT / "stages/11_dynamics/output/step08_independent_validation/step08_all_runs_validation.tsv")
    fva_cmp = read_tsv(ROOT / "stages/11_dynamics/output/step08_independent_validation/step08_cstr_vs_stage9_fva.tsv")
    ta_audit = read_tsv(ROOT / "stages/09_gate2/output/step11_repaired/step11_timeout_vs_infeasible_audit.tsv")
    conv = read_tsv(ROOT / "stages/11_dynamics/output/step07_remediated/step07_convergence_study.tsv")
    loo_fix = {r["consortium_id"]: r for r in read_tsv(ROOT / "stages/09_gate2/output/step11_repaired/step11_loo_corrected_cci.tsv")}

    n_fva_in = sum(1 for r in fva_cmp if r["in_fva95_window"] == "YES")
    n_fva_tot = len(fva_cmp)
    n_ta_tl = sum(1 for r in ta_audit if r.get("source") == "STAGE9_TIER_A" and r.get("new_status") == "TIME_LIMIT")
    n_trace_aa = sum(1 for r in s11_val if "TRACE_AA" in r.get("strict_verdict", ""))
    miet_dt1 = [r for r in conv if "01532" in r["run_id"] and float(r["dt_h"]) == 1.0]
    miet_dt_pct = miet_dt1[0]["rel_diff_CH4_vs_025h_pct"] if miet_dt1 else "20.660"

    risks = [
        ("R-01", "H2 Competition", "Pool_B_K4_00007 (metz+mth); pairwise mbg/mfi/mhu", "MEDIUM", "HIGH", "Model-predicted",
         "4 H2_COMPETITOR pairs flagged in Stage 8.6 (MRO 0.1818-0.6667); metz+mth co-occur in Pool_B_K4_00007 (metz washes to 0.013 in dFBA CSTR vs mth 0.695).",
         "Monitor mcrA/16S ratios (Bench Meas. #3); consider Pool_B_K3_00005 runner-up (no mth/metz competition).", "OPEN_MONITOR", "stages/08_pairs_dg/output/step06_resolved/step06_pair_decisions_resolved.tsv"),
        ("R-02", "Acetate Accumulation", "Classic K=2 pairs (sfu+mhu, swo+mhu, pth+mth); all DIET/MIET under VFA shock", "HIGH", "HIGH", "Model-predicted",
         "Strict Stage 9 T1 flat K=2 = 0/4 FAIL because M5-free pairs leave acetate un-methanized (T1d +M5 boosts CH4 2.01-2.91x). High-Ac Ks: mthr 17.4 mM, mba 4.6 mM, mma 3.0 mM vs mcj 1.2 mM.",
         "Include an M5 acetoclast (mcj preferred for low effluent Ac; threshold 0.007-0.070 mM). Verify Ac peak-and-drop in Bench Meas. #1.", "OPEN_DESIGN_REQUIRED", "analysis/stop_check_C.txt"),
        ("R-03", "Signal Interference / Unscreened Antagonism", "All 18 active Pool A/B strains (M7 QS, bacteriocins, prophages, AMR, metals)", "HIGH", "UNKNOWN", "To be computed",
         "Stage 3 Steps 3.1 (CARD/AMRFinderPlus), 3.3 (BacMet), 3.4 (geNomad), 3.5 (antiSMASH), 3.6 (QS M7), 3.7-3.8 remain SKIPPED_BY_USER (only Step 3.2 VFDB executed).",
         "Run optional full Stage 3 screens (AMR, MGE, BGCs, QS) prior to environmental release or scale-up. Do NOT cite Stage 3 as PASS.", "OPEN_GATE2_HOLD", "stages/04_filter/output/step06_stage3_flags_status.tsv"),
        ("R-04", "Biosafety & Pathogenicity", "18 active Pool A/B vs Pool C (pae, smar, ppu, cgt, son)", "HIGH", "LOW", "Literature-informed hypothesis",
         f"18 active strains: literature BSL-1 & 0 strict VFDB hits (80/80). Hard-vetoed Pool C: pae (BSL-2, VFDB={vfdb['pae']['vfdb_strict_hits_80_80']}), smar (BSL-2, VFDB={vfdb['smar']['vfdb_strict_hits_80_80']}), ppu (BSL-1 HV1, VFDB={vfdb['ppu']['vfdb_strict_hits_80_80']}). Official ATCC/DSMZ BSL certs still pending.",
         "Obtain ATCC/DSMZ material-transfer & BSL-1 certificates before culturing any strain; keep pae/smar/ppu strictly excluded.", "OPEN_EXTERNAL_CERT", "stages/04_filter/output/step06_stage3_flags_status.tsv"),
        ("R-05", "Single Points of Failure (SPOF)", "01536 (gme), 00615 (mma), 00007 (mthr,pth), 00005 (mthr,pth)", "HIGH", "MEDIUM", "Model-predicted",
         f"Post-9.11 SPOFs: Pool_A_K5_02154 = {loo_fix['Pool_A_K5_02154']['new_SPOF']} (R={loo_fix['Pool_A_K5_02154']['new_R']}), 01532 = none (R=0.9078), 01147 = none (R=0.9079); 01536 = gme (R=0.8931), 00615 = mma (R=0.5284), 00007 = mthr,pth (R=0.6248).",
         "Prefer 0-SPOF consortia (02154 for DIET, 01532 for MIET) when washout resilience matters; verify per-member dropout retention in Bench Meas. #6.", "MITIGATED_BY_PORTFOLIO", "stages/09_gate2/output/step11_repaired/step11_loo_corrected_cci.tsv"),
        ("R-06", "SRB / H2S Competition", "dpr in Pool_A_K5_02154, Pool_A_K5_01147, Pool_A_K4_01955", "MEDIUM", "MEDIUM", "Literature-informed hypothesis",
         "D. propionicus DSM 2032 is a sulfate-reducing bacterium; sulfate presence diverts propionate/e- from CH4 to toxic H2S (Step 4.5 CAUTION).",
         "Use strictly sulfate-free medium for Bench Meas. #1-7; fallback to 0-flag 01532 (MIET) or 00615 (DIET) if feedstock contains SO4^2-.", "OPEN_OPERATIONAL", "stages/04_filter/output/step05_kinetics_h2_acetate.tsv"),
        ("R-07", "Missing Kinetics & Unnamed Species", "mvc (Pool A) & metz (Pool B)", "MEDIUM", "HIGH", "To be computed",
         "mvc (Z-761) & metz (MT-2) have NR Monod Ks/mu_max in 109-DOI dataset. metz also shows <80% ANI to mth (unnamed GTDB s__Methanothermobacter_A sp003584625, PENDING_TYGS_WEB).",
         "Upload metz_genome.fna to TYGS web; measure Ks/mu_max during calibration or prioritize 0-flag 01532/00615.", "OPEN_PENDING_CALIBRATION", "stages/01_genomes/output/step07_master_genome_inventory.tsv"),
        ("R-08", "Salinity Compatibility (Portfolio Clarified)", "mac (2-4 g/L NaCl opt) vs mcj (freshwater salt-sensitive); 0/11 specified consortia pair BOTH", "LOW", "LOW", "Literature-informed hypothesis",
         "None (0/11) of the specified Stage 12 consortia co-culture mac + mcj together (broader Stage 4 pool has 167 mac+mcj combinations; marine mmp eliminated -> 0). 01536/01532 pair salt-sensitive mcj with broad-range mma (0-4.7% NaCl, 0.1 M opt); 02154 contains mac without mcj.",
         "Keep freshwater low-salt medium (~0.5-1.0 g/L NaCl) for mcj-containing consortia (01536/01532); avoid adding >2 g/L NaCl if mcj is present.", "MITIGATED_BY_SELECTION", "stages/04_filter/output/step03_ph_salinity_check.tsv"),
        ("R-09", "Suboptimal Temperature Distance", "gme, mbg (|dT|>=5 C in 35 C), gsu (Tmax=35 C), metz/mth (|dT|=5-10 C in 55 C)", "LOW", "MEDIUM", "Literature-informed hypothesis",
         "35 C sits 5 C above gme/gsu Topt (30 C) & at gsu Tmax=35 C; 55 C sits 5-10 C below metz/mth Topt (60-65 C).",
         "Log actual vessel temperature tightly; consider 30-33 C or 58-60 C sensitivity check if growth lags during Bench Meas. #1.", "DOCUMENTED", "stages/04_filter/output/step02_temperature_split.tsv"),
        ("R-10", "55 C Thermodynamic dH0 Uncertainty", "All Pool B (55 C) reactions, especially M4f & M5", "MEDIUM", "MEDIUM", "Model-predicted",
         "equilibrator-api 0.6.0 lacks full dH0 terms; van 't Hoff check gives bias (vh - eq0.6): M1=-0.05, M2=+2.63, M3=+1.10, SAOB=-1.58, M4=+3.41, M4f=-14.52, M5=-6.52 kJ/mol.",
         "Use van 't Hoff corrected bounds for Pool B planning (pH2 1.90-26.82 Pa); confirm dissolved H2/formate experimentally (Bench Meas. #4).", "DOCUMENTED", "stages/08_pairs_dg/output/step06_resolved/step06_vant_hoff_55C_comparison.tsv"),
        ("R-11", "Non-Atomic DIET Proxy & Unproven Conductivity", "All DIET-wired consortia (02154, 01536, 00615, 00010)", "HIGH", "HIGH", "Design constraint",
         f"e_diet_e/e0 (charge -1, formula='') is an explicit FBA pseudo-metabolite, NOT mechanistic charge transport. Stage 10 caps ALL calls at 'partial' (colabfold_batch unavailable; mba/mcj/mthr='{s10['mba']['stage10_competence_call_pdf_capped']}'). Poised -0.7 V cathode disrupts gme DIET (109-DOI note).",
         "Prove DIET vs MIET directly in Bench Meas. #4 (dissolved H2/For) and #5 (conductive amendment + H2-incompetent acceptor + PilA/cyt mutant).", "OPEN_BENCH_REQUIRED", "stages/10_diet_structure/output/step05_competence/step10_05_diet_competence_calls.tsv"),
        ("R-12", "Pure DIET Acetate Dominance & CSTR Washout", "R01/R02/R03/R07 pure DIET consortia at D=0.02 h-1", "MEDIUM", "HIGH", "Model-predicted",
         f"Unforced dFBA lets gme+mac/mcj exhaust Ac while leaving Prop/But/EtOH largely untouched (R01 VFA_NO_AC CH4=0.37350 mmol). Only {n_fva_in}/{n_fva_tot} CSTR final fractions fall inside Stage 9 0.95x mu* FVA window (4/5 in MIET 01532!).",
         "Operate CSTR at HRT 10-20 d (D=0.0021-0.0042 h-1: restores 5/5 persistence in 02154!) or co-run MIET+DIET/granule retention.", "MITIGATED_BY_HRT", "stages/11_dynamics/output/step08_independent_validation/step08_cstr_vs_stage9_fva.tsv"),
        ("R-13", "MIET dFBA Time-Step Chatter & H2-Pulse Sensitivity", "R05_MIET_01532 (and sharp-cutoff MIET runs)", "MEDIUM", "HIGH", "Model-predicted",
         f"Convergence study: R01_DIET_02154 converges to 0.028% dCH4 at dt=1.0 vs 0.25 h, whereas R05_MIET_01532 varies {miet_dt_pct}% (28.68700 vs 36.15718 mmol) due to sharp zero-floor p_crit=8.25 Pa switching (also shifts SCEN_01532_MIET_H2pulse_24h pH2_max 5051.74->500.48 Pa while CH4 moves only +0.15%).",
         "Use dt<=0.25 h or smooth thermodynamic sigmoid when calibrating MIET dynamics to bench time series.", "DOCUMENTED", "stages/11_dynamics/output/step07_remediated/step07_convergence_study.md"),
        ("R-14", "Model & Solver Artifacts", "Stage 6b gsu; Stage 9.11 Tier A; Stage 11b R13a", "LOW", "MEDIUM", "Model-predicted",
         f"gsu gapseq ferments fumarate alone (0.442; EX_cpd00106_e0=0 enforced in cocultures); {n_ta_tl} Tier A rows remain TIME_LIMIT (not INFEASIBLE); {n_trace_aa} R13a runs emit trace AA-only CH4 (0.07105/0.02991 vs R13b 0.00005).",
         "Keep fumarate closed for gsu AD runs; rerun TIME_LIMIT rows only if expanding beyond top-20.", "DOCUMENTED", "stages/09_gate2/output/step11_repaired/step11_timeout_vs_infeasible_audit.tsv"),
        ("R-15", "Statistical Power of Validity Tests", "Stage 9 T3 (DIET K=2) & Bench Meas. #7 (n=4 consortia)", "LOW", "HIGH", "Design constraint",
         "DIET K=2 has n_pop=12 (1/12=8.3%>5%; strict >p95 impossible for n<=20, min n=21). Bench Meas. #7 tests only 4 consortia.",
         "Label DIET K=2 honestly as TIE_FINITE_SAMPLE (not PASS). Do NOT quote a p-value in Bench Meas. #7 (PDF p. 22).", "DOCUMENTED", "stages/09_gate2/output/step10_resolved/step10_t3_exact_stats.tsv"),
        ("R-16", "Pending PyCoMo XML / Stage 9 FVA Exports", "Pool_A_K5_02154, Pool_A_K3_00615, Pool_A_K5_01532 (PyCoMo), Pool_A_K4_01955", "LOW", "HIGH", "To be computed",
         "02154 & 01955 now have a supplemental Stage 12 Gate-2 addendum (step12_01_02154_01955_gate2_addendum.tsv), but remain outside Stage 9.7 top-8 FVA slate (12/40 rows) and lack exported PyCoMo XMLs (4/11 portfolio XMLs remaining).",
         "Run stage09_step02_pycomo_build.py --max-export and extend step07 FVA on demand before wet-lab hand-over.", "OPEN_OPTIONAL", "stages/09_gate2/output/step11_repaired/step11_abundance_windows_fractions_only.tsv"),
        ("R-17", "sfu Borderline CheckM2 Contamination", "sfu (GCF_000014965.1) in 02154, 01536, 00615, 01532, 01955, 00038", "LOW", "LOW", "Model-predicted",
         f"Local CheckM2 scored sfu at {inv['sfu']['completeness_pct']}%/{inv['sfu']['contamination_pct']}% (0.01% under <5.0% threshold). Independently verified against GTDB published CheckM2 ({inv['sfu']['gtdb_checkm2_comp_cont']}%, General model); complete 1-contig type strain.",
         "Retain sfu with explicit CheckM2 flag; confirm culture purity (16S/shotgun) upon ATCC/DSMZ receipt.", "DOCUMENTED", "stages/01_genomes/output/step07_master_genome_inventory.tsv"),
        ("R-18", "KEGG Same-Species Different-Strain KO Mappings", "6 strains total (mba, mfi, mma active in Stage 12 portfolio; ckl, dsy, mmp excluded)", "LOW", "MEDIUM", "Literature-informed hypothesis",
         "Stage 2.2 KEGG link/ko mapped 6 genomes to sibling strains of the same species. Deep PGAP audit confirmed 195/210 (92.9%) exact marker agreement (7 KEGG-only, 8 potential diff-strain misses).",
         "Optionally upload local PGAP .faa for mba/mfi/mma to KofamKOALA web (step02_kofamkoala_6_strains_checklist.md).", "OPEN_OPTIONAL", "stages/02_capability/output/step02_diff_strain_full_marker_audit.tsv"),
        ("R-19", "Intra-Guild METH_METH Competition & 0.0003 CCI Tie", "02154 (mac+mma; 0.9097) vs 01536 (mcj+mma+mvc; 0.9094); 01532 (mcj+mma)", "MEDIUM", "MEDIUM", "Literature-informed hypothesis",
         "Co-occurring acetoclasts compete for acetate (mcj Ks=1.2 mM vs mma 3.0 mM vs mac NR), and 02154 vs 01536 differ by only 0.0003 CCI (< weight-shift uncertainty tau=0.50-0.80). High acetate favors Methanosarcina; low acetate favors Methanothrix.",
         "Treat 02154 and 01536 as a virtual tie in Bench Meas. #7; monitor mcj:mma ratio vs effluent acetate in Bench Meas. #1 & #3.", "OPEN_MONITOR", "stages/12_spec/output/step02_interactions/step12_02_pairwise_interactions.tsv"),
    ]

    fields = [
        "risk_id", "category", "affected_consortia_or_strains", "severity", "likelihood",
        "evidence_class", "quantitative_basis", "mitigation_or_gate", "residual_status", "source_file",
    ]
    rows = [dict(zip(fields, r)) for r in risks]
    write_tsv(OUT_DIR / "step12_03_risk_register.tsv", fields, rows)

    sev_cnt = Counter(r["severity"] for r in rows)
    ev_cnt = Counter(r["evidence_class"] for r in rows)

    lines = [
        "# Stage 12 — Step 12.3: Identified Risks & Complete Risk Register (v2 Remediated)",
        "",
        "> **Designation:** Preliminary in-silico consortium design, pending experimental calibration.",
        f"> **Generated (UTC):** `{datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}` | **Total risks:** **`{len(rows)}`** (`HIGH={sev_cnt['HIGH']}`, `MEDIUM={sev_cnt['MEDIUM']}`, `LOW={sev_cnt['LOW']}`)",
        "",
        "| ID | Category | Affected | Sev | Lik | Evidence Class | Residual | Mitigation / Gate |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        lines.append(f"| `{r['risk_id']}` | {r['category']} | {r['affected_consortia_or_strains']} | **{r['severity']}** | {r['likelihood']} | `{r['evidence_class']}` | `{r['residual_status']}` | {r['mitigation_or_gate']} |")
    lines += [
        "",
        "## Evidence-Class Breakdown (Risk Register)",
        "- " + ", ".join(f"**{k}**: `{v}`" for k, v in sorted(ev_cnt.items())),
        "",
        "Full quantitative basis & source files: [step12_03_risk_register.tsv](step12_03_risk_register.tsv).",
        "",
    ]
    (OUT_DIR / "step12_03_risk_register.md").write_text("\n".join(lines), encoding="utf-8")

    audit = [
        "Stage 12 — Step 12.3 Risk Register Audit (v2 Remediated)",
        "========================================================",
        f"Timestamp (UTC): {datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}",
        f"Total risks registered: {len(rows)}",
        f"Severity counts: {dict(sev_cnt)}",
        f"Evidence class counts: {dict(ev_cnt)}",
        f"R-08 clarified (0/11 mac+mcj), R-17 sfu 4.99%, R-18 6 diff-strain KEGG, R-19 METH_METH + 0.0003 tie added.",
        "STATUS: DONE (v2 remediated; documentation only, no simulation)",
    ]
    AUDIT_PATH.write_text("\n".join(audit) + "\n", encoding="utf-8")
    print("\n".join(audit))


if __name__ == "__main__":
    main()
